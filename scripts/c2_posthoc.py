#!/usr/bin/env python
"""C2 formal run, POST-HOC DESCRIPTIVE calculations (closed-door review round 1, 2026-10-30).  Not pre-registered; not part of F1/F2.
Reads only runs/c2_formal_20261025/merged and report_auto.md.  Does not modify any registered analysis code or output.
  (a) F2 contrast recomputed with lever restricted to 0.5-4 m (and matched-severity offset), several visible-class severities.
  (b) per-class Delta10/30/60 vs severity table, copied from report_auto.md section 3 (R=cal) -- no recomputation.
Run: systemd-run --user --scope -q -p MemoryMax=4G -p MemorySwapMax=0 python scripts/c2_posthoc.py"""
import re, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
from coast import c2_analysis as an
from coast.c2 import FAULT_GRID

RUN = ROOT / "runs/c2_formal_20261025"; OUT = RUN / "posthoc"; OUT.mkdir(exist_ok=True)
P = an.read_jsonl([RUN / "merged/results_formal.jsonl"]); B = an.read_jsonl([RUN / "merged/results_base.jsonl"])
P = an.restrict(P, an.accepted_worlds(P)); B = an.restrict(B, an.accepted_worlds(B))
ok = lambda cs: [c for c in cs if not c.get("failed")]
pool = ok(B) + [c for c in ok(P) if c["label"] == "base"]
pthr = {w: an.calibrate_pairs(pool, "cal", win=w) for w in ("init", "bias")}
cat_of = {"A": "absorbed", "V": "visible"}

def pw(label):
    cls = label.split(":")[0]
    return an.paired_power_by_drive(P, pthr[an.eff_window(cls)], label, "cal", "nis", "two")

def avg(ps):
    ds = sorted(set.intersection(*[set(p) for p in ps]))
    return {d: float(np.mean([p[d] for p in ps])) for d in ds}

def contrast(abs_labels, vis_labels):
    # one pseudo-class per category: its per-drive power = mean over its member cells (same as f2_contrast's mean over classes)
    power = {"A": avg([pw(l) for l in abs_labels]), "V": avg([pw(l) for l in vis_labels])}
    return an.f2_contrast(power, cat_of, ["A", "V"])

variants = []
for name, vis in (("visible = biasdrift:16 + gap:4 (registered top)", ["biasdrift:16", "gap:4"]),
                  ("visible = biasdrift:6 + gap:2 (non-brute-force)", ["biasdrift:6", "gap:2"])):
    variants.append((name, "registered: lever:16 + offset:16", ["lever:16", "offset:16"], vis))
    for s in ("0.5", "1", "2", "4"):
        variants.append((name, f"lever:{s} + offset:{s} (matched)", [f"lever:{s}", f"offset:{s}"], vis))
    variants.append((name, "lever 0.5,1,2,4 pooled + offset 0.5,1,2,4 pooled", [f"{c}:{s}" for c in ("lever", "offset") for s in ("0.5", "1", "2", "4")], vis))
    variants.append((name, "lever:4 only (no offset)", ["lever:4"], vis))
    variants.append((name, "lever 0.5,1,2,4 pooled only (no offset)", [f"lever:{s}" for s in ("0.5", "1", "2", "4")], vis))

L = ["# C2 post-hoc descriptive calculations (NOT pre-registered; proposed after closed-door review round 1, 2026-10-30)", "",
     "Source: runs/c2_formal_20261025/merged (results_formal.jsonl, results_base.jsonl), same A3 analysis set, same paired seed-pair thresholds (cal, 5%) and same estimator "
     "(`coast.c2_analysis.f2_contrast`, 17 drive-cluster bootstrap, seed 0) as the registered F2.  Descriptive only: no p-values, no change to F1/F2.", "",
     "## (a) F2-style contrast with lever restricted to 0.5-4 m", "",
     "Power = paired two-sided NIS detection power (drive mean). absorbed minus visible; registered direction was negative.", "",
     "| visible set | absorbed set | power absorbed | power visible | diff [95% CI] |", "|---|---|---|---|---|"]
for vn, an_, a, v in variants:
    f = contrast(a, v)
    L.append(f"| {vn} | {an_} | {f['mean_absorbed']:.3f} | {f['mean_visible']:.3f} | {f['diff']:+.3f} [{f['lo']:+.3f}, {f['hi']:+.3f}] |")
L += ["", "Per-cell paired NIS power (drive mean) for the cells used:", "", "| cell | power |", "|---|---|"]
for lb in ["lever:0.5", "lever:1", "lever:2", "lever:4", "lever:8", "lever:16", "offset:4", "offset:16", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4"]:
    L.append(f"| {lb} | {an.fmt_power(float(np.mean(list(pw(lb).values()))))} |")

# (b) quote report_auto section 3
auto = (RUN / "report_auto.md").read_text().split("\n")
i = next(k for k, l in enumerate(auto) if l.startswith("## 3. R = calibrated")); j = next(k for k in range(i + 1, len(auto)) if auto[k].startswith("## 4."))
L += ["", "## (b) Delta10 / Delta30 / Delta60 vs severity, R=cal (copied from report_auto.md section 3, not recomputed)", "",
      "| cell | class | d10 | d30 | d60 | dNIS | paired NIS power | paired along power | unhealed |", "|---|---|---|---|---|---|---|---|---|"]
for l in auto[i:j]:
    if l.startswith("| ") and ":" in l.split("|")[1] and not l.startswith("| cell"):
        r = [x.strip() for x in l.strip().strip("|").split("|")]
        sh = lambda s: s.replace(" (在此門檻下不可偵測)", "")
        L.append(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} | {r[5]} | {sh(r[7])} | {sh(r[10])} | {r[13]} |")
(OUT / "posthoc.md").write_text("\n".join(L) + "\n")
print("\n".join(L[:30]))
