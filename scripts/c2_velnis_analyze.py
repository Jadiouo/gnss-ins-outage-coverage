#!/usr/bin/env python
"""POST HOC -- not part of C2 §12 preregistration.  Analysis of the velocity-innovation NIS run -> runs/c2_velnis_20261031/velnis.md + tables/*.csv.
Same mechanics as c2_detectors_analyze.py: thresholds = pooled within-drive seed-pair differences of the 12 fault-free seeds (2.5 % per tail), paired power =
share of (fault - same-world baseline) differences beyond the threshold, drive mean over 6 seeds, 95 % drive-cluster bootstrap CI (2000 resamples)."""
import argparse, csv, json, re, sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts")); sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import c2_detectors_lib as D
import c2_supp_lib as S
from coast import c2, c2_analysis as A

DETS = ("nis_mean", "nisv_mean", "nispv_mean", "nis_w30max", "nisv_w30max", "nispv_w30max")
NAME = {"nis_mean": "pos NIS (2-D) mean", "nisv_mean": "(v) vel NIS (2-D) mean", "nispv_mean": "(pv) joint NIS (4-D) mean",
        "nis_w30max": "pos NIS 30 s max", "nisv_w30max": "(v) 30 s max", "nispv_w30max": "(pv) 30 s max"}
WIN = lambda cls: "bias" if cls == "biasdrift" else "init"
MAIN = [("delay", None), ("gap", None), ("offset", None), ("biasdrift", (3, 6, 16)), ("lever", (4, 16)), ("qscale", (0.1, 0.3)), ("rscale", None), ("transpose", None), ("yaw90", None)]


def load(fn):
    X = defaultdict(lambda: defaultdict(dict)); n = 0
    for l in open(fn):
        if l.strip():
            c = json.loads(l); n += 1
            if not c.get("failed"):
                X[c["label"]][c["drive"]][c["seed"]] = c
    return X, n


def thresholds(X, win):
    return {d: S.pair_thr(D.pooled_pair_diffs({drv: {s: c["det"][win][d] for s, c in m.items()} for drv, m in X["base"].items()})) for d in DETS}


def power(X, label, win, thr, mode="two"):
    per = {d: defaultdict(list) for d in DETS}; dm = {d: defaultdict(list) for d in DETS}
    for drv, m in X[label].items():
        for s, c in m.items():
            b = X["base"].get(drv, {}).get(s)
            if b is None:
                continue
            for d in DETS:
                x = c["det"][win][d] - b["det"][win][d]
                if np.isfinite(x):
                    per[d][drv].append(float(S.rejects(x, thr[d], mode))); dm[d][drv].append(x)
    res = {}
    for d in DETS:
        v = np.array([np.mean(a) for a in per[d].values() if a])
        res[d] = (float(v.mean()), *D.boot_ci(v)) if len(v) else (float("nan"),) * 3
        res[d + "_delta"] = float(np.mean([np.mean(a) for a in dm[d].values() if a])) if dm[d] else float("nan")
    return res


def fmt(p, lo=None, hi=None):
    if not np.isfinite(p):
        return "n/a"
    s = "0" if p == 0 else f"{p:.2f}"
    return s if lo is None else f"{s} [{lo:.2f},{hi:.2f}]"


def report_v2_cols(path):
    """cell -> (paired corr two, abs NIS two) from report_v2 section 3 (R = cal); '0 (...)' -> 0.0."""
    md = Path(path).read_text().split("## 3. R = calibrated")[1].split("## 4. R conservative")[0]; out = {}
    num = lambda s: 0.0 if s.startswith("0 ") or s == "0" else float(s.split()[0])
    for l in md.splitlines():
        if l.startswith("| ") and ":" in l.split("|")[1]:
            c = [x.strip() for x in l.strip().strip("|").split("|")]
            out[c[0]] = (num(c[11]), num(c[12]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "runs/c2_velnis_20261031/out")); ap.add_argument("--dest", default=str(ROOT / "runs/c2_velnis_20261031"))
    ap.add_argument("--prev", default=str(ROOT / "runs/c2_detectors_20261031")); ap.add_argument("--formal", default=str(ROOT / "runs/c2_formal_20261025"))
    ap.add_argument("--note", default=""); ap.add_argument("--reading", default="")
    a = ap.parse_args()
    X, ncell = load(Path(a.out) / "results.jsonl"); dest = Path(a.dest); (dest / "tables").mkdir(exist_ok=True)
    labels = [c2.fault(cls, v)["label"] for cls, (_, vals) in c2.FAULT_GRID.items() for v in vals]
    thr = {w: thresholds(X, w) for w in ("init", "bias")}
    P = {lb: power(X, lb, WIN(lb.split(":")[0]), thr[WIN(lb.split(":")[0])]) for lb in labels}
    PU = {lb: power(X, lb, WIN(lb.split(":")[0]), thr[WIN(lb.split(":")[0])], "up") for lb in labels}
    # ---- consistency 1: position NIS vs the earlier detector run (same arithmetic) and vs the C2 formal results
    prev = {}
    for l in open(Path(a.prev) / "out/results.jsonl"):
        if l.strip():
            c = json.loads(l)
            if not c.get("failed"):
                prev[(c["label"], c["drive"], c["seed"])] = c
    cal = A.read_jsonl([Path(a.formal) / "merged/results_formal.jsonl", Path(a.formal) / "merged/results_base.jsonl"])
    fnis = {(c["label"], c["drive"], c["seed"]): A.stat(c, "nis") for c in cal if c["setting"] == "cal" and not c.get("failed")}
    d_prev = 0.0; d_form = 0.0; n_prev = n_form = n_miss = 0; d_prev_w = 0.0
    for lb in ["base"] + labels:
        for drv, m in X[lb].items():
            for s, c in m.items():
                w = WIN(c["cls"]) if lb != "base" else "init"; k = (lb, drv, s)
                if k in prev:
                    d_prev = max(d_prev, abs(c["det"][w]["nis_mean"] - prev[k]["det"][w]["nis_mean"])); n_prev += 1
                    d_prev_w = max(d_prev_w, abs(c["det"][w]["nis_w30max"] - prev[k]["det"][w]["w30max"]) if np.isfinite(prev[k]["det"][w]["w30max"]) else 0)
                else:
                    n_miss += 1
                if k in fnis:
                    d_form = max(d_form, abs(c["det"][w]["nis_mean"] - fnis[k])); n_form += 1
    # power consistency vs the earlier tables
    pp = {}
    for r in csv.DictReader(open(Path(a.prev) / "tables/power_all.csv")):
        if r["detector"] == "nis_mean":
            pp[r["cell"]] = float(r["pooled_two"])
    dpow = max(abs(P[lb]["nis_mean"][0] - pp[lb]) for lb in labels)
    # in-sample false alarm of the new detectors on fault-free seed pairs
    fa = {}
    for w in ("init", "bias"):
        for d in DETS:
            n = r_ = 0
            for drv, m in X["base"].items():
                ks = sorted(m)
                for x in ks:
                    for y in ks:
                        if x != y:
                            n += 1; r_ += bool(S.rejects(m[x]["det"][w][d] - m[y]["det"][w][d], thr[w][d], "two"))
            fa[(w, d)] = r_ / n
    # fault-free level of the means (consistency of the model: pos 2, vel 2, joint 4)
    lev = {d: float(np.nanmean([c["det"]["init"][d] for m in X["base"].values() for c in m.values()])) for d in DETS}
    levmed = {d: float(np.nanmedian([c["det"]["init"][d] for m in X["base"].values() for c in m.values()])) for d in DETS}
    rv2 = report_v2_cols(Path(a.formal) / "report_v2.md")
    # ---- csv
    with open(dest / "tables/power_all.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["cell", "detector", "paired_two", "lo", "hi", "paired_up", "mean_paired_delta"])
        for lb in labels:
            for d in DETS:
                wr.writerow([lb, d, *[f"{v:.4f}" for v in P[lb][d]], f"{PU[lb][d][0]:.4f}", f"{P[lb][d + '_delta']:.4f}"])
    with open(dest / "tables/thresholds.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["window", "detector", "lo", "hi", "up", "n_pairs", "fa_in_sample_two"])
        for w in ("init", "bias"):
            for d in DETS:
                t = thr[w][d]; wr.writerow([w, d, f"{t['lo']:.5g}", f"{t['hi']:.5g}", f"{t['up']:.5g}", t["n"], f"{fa[(w, d)]:.4f}"])
    with open(dest / "tables/consistency.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["check", "value", "n"])
        wr.writerow(["max |pos NIS mean - earlier detectors run|", f"{d_prev:.3g}", n_prev]); wr.writerow(["max |pos NIS 30s-max - earlier detectors run|", f"{d_prev_w:.3g}", n_prev])
        wr.writerow(["max |pos NIS mean - C2 formal stored|", f"{d_form:.3g}", n_form]); wr.writerow(["max |paired power diff vs earlier power_all.csv|", f"{dpow:.3g}", len(labels)])
    # ---- markdown
    L = []; W = L.append
    W("POST HOC — not part of C2 §12 preregistration\n")
    W("# C2: does NIS see these faults when the velocity innovation is included? (review item M1, 2026-10-31)\n")
    W("Answers the question whether 'NIS cannot see offset / delay / gap / slow bias' is only a consequence of `inject.py` / the C2 runs using the 2-D horizontal POSITION innovation. "
      "Seen-after-the-fact; no p-values; no change to F1/F2. Inferences are marked 【推論】. Scripts: scripts/c2_velnis.py, c2_velnis_lib.py, c2_velnis_analyze.py; raw runs/c2_velnis_20261031/out/results.jsonl (not for git).\n")
    W("## Design and definitions\n")
    W(f"- Same worlds, thresholds and rule as the full-scale detector analysis (runs/c2_detectors_20261031): 17 drives x fault seeds 1000-1005, all {len(labels)} grid levels + same-world baseline, baseline seeds 1006-1011 for thresholds, R = cal, gate on, binned resampler, regular synthetic IMU, no forks. {ncell} cells. "
      "Threshold = pooled within-drive seed-pair differences of the 12 fault-free seeds, 2.5 % per tail (two-sided, primary); paired power = share of (fault - same-world baseline) differences beyond it; drive mean over 6 seeds, 95 % drive-cluster bootstrap CI. Exactly 0 = undetectable at this threshold, not 'no effect'.")
    W("- The statistics are computed in an own copy of the filter loop (scripts/c2_velnis_lib.py::run_filter_vel; src/coast untouched) with the identical order of operations, over the same accepted post-burn-in updates as all earlier C2 detectors (window 'init' = init + 120 s; 'bias' = after the ramp, used for biasdrift).")
    W("- pos NIS: 2-D position innovation z[:2], S[:2,:2] -- the registered statistic, unchanged.")
    W("- (v) velocity NIS, 2-D: zv = V_gnss - v, Sv = Hv P Hv' + Rv. The filter updates SEQUENTIALLY (position, then velocity), and (v) is formed at the point where the filter itself forms the velocity innovation, i.e. with the state and covariance AFTER the position update and BEFORE the velocity update. So it is the velocity innovation conditional on the position measurement of the same epoch (a rejected position update leaves the state untouched; such epochs are not recorded, as for pos NIS).")
    W("- (pv) joint NIS, 4-D: stacked [east, north position innovation; east, north velocity innovation], both taken BEFORE the position update, S = H P- H' + blockdiag(Rp[:2,:2], Rv), H = [Hp[:2]; Hv].")
    W("- 【判斷】 Choice of (pv): I use the true joint statistic (both innovations from the prior) rather than pos NIS + (v). Reason: it is the statistic whose null is exactly chi2(4) for a consistent filter and it uses the full cross-covariance between position and velocity errors (which the sequential (v) only uses implicitly through the position update). It is not the same number as the sequential sum: by the Gaussian chain rule, 3-D position NIS + sequential (v) equals the 5-D joint (3-D position + velocity) exactly (tested, tests/test_c2_velnis.py), but the 4-D joint drops the vertical position channel, so pos2 + (v) != (pv) in general. (v) alone isolates the velocity channel; (pv) is the 'everything the horizontal GNSS measurement says' statistic.")
    W("- Each statistic is reported as run mean and as the maximum of 30-s trailing-window means (same as detector (b) of the earlier analysis).\n")
    W("Fault-free level of the run means (mean / median over the 204 baseline runs, window init; ideal 2 / 2 / 4): " + "; ".join(f"{d}: {lev[d]:.2f} / {levmed[d]:.2f}" for d in DETS[:3]) + "\n")
    W("## Consistency with the earlier implementations\n")
    W(f"- Position NIS mean vs the earlier full-scale detector run (c2_detectors, same arithmetic): {n_prev} cells, max |diff| = {d_prev:.3g}; 30 s-window max: {d_prev_w:.3g}. Cells without a counterpart: {n_miss}.")
    W(f"- Position NIS mean vs the stored C2 formal results (c2_formal_20261025): {n_form} cells, max |diff| = {d_form:.3g} (the earlier detector run had 1.55e-08).")
    W(f"- Paired power of pos NIS mean vs tables/power_all.csv of the earlier run: max |diff| over {len(labels)} cells = {dpow:.3g}.\n")
    W("## Thresholds (two-sided half-width, paired units) and in-sample false-alarm\n")
    W("| window | " + " | ".join(DETS) + " |"); W("|---|" + "---|" * len(DETS))
    for w in ("init", "bias"):
        W(f"| {w} | " + " | ".join(f"{thr[w][d]['hi']:.3g} (FA {fa[(w, d)]:.3f})" for d in DETS) + " |")
    W("")
    sel = []
    for cls, vals in MAIN:
        for lb in labels:
            c_, v_ = lb.split(":")
            if c_ == cls and (vals is None or float(v_) in [float(x) for x in vals]):
                sel.append(lb)
    W("## 1. Main table: paired two-sided power [95 % drive-cluster CI], mean-NIS detectors\n")
    W("dNIS_v = mean paired change of the run-mean velocity NIS (fault - baseline), in NIS units (ideal level 2).\n")
    W("| cell | pos NIS (registered) | (v) velocity NIS | (pv) joint 4-D NIS | dNIS_v |"); W("|---|---|---|---|---|")
    for lb in sel:
        W(f"| {lb} | " + " | ".join(fmt(*P[lb][d]) for d in ("nis_mean", "nisv_mean", "nispv_mean")) + f" | {P[lb]['nisv_mean_delta']:+.3f} |")
    W("\n## 2. Same cells, 30 s window-max statistics\n")
    W("| cell | pos NIS 30 s max | (v) 30 s max | (pv) 30 s max |"); W("|---|---|---|---|")
    for lb in sel:
        W(f"| {lb} | " + " | ".join(fmt(*P[lb][d]) for d in ("nis_w30max", "nisv_w30max", "nispv_w30max")) + " |")
    W("\n## 3. Registered-but-unreported detectors (taken from report_v2, not recomputed)\n")
    W("From runs/c2_formal_20261025/report_v2.md section 3 (R = cal): 'PAIRED corr two' = the registered NIS-vs-speed correlation detector; 'abs NIS two' = ABSOLUTE position-NIS threshold (quantiles of fault-free runs, not seed-pair differences). Both use the position innovation only. No velocity version of either was computed here.\n")
    W("| cell | PAIRED corr two | abs NIS two (position) |"); W("|---|---|---|")
    for lb in sel:
        if lb in rv2:
            W(f"| {lb} | {fmt(rv2[lb][0])} | {fmt(rv2[lb][1])} |")
    W("\n## 4. All cells (paired two-sided power; CIs and one-sided values in tables/power_all.csv)\n")
    W("| cell | " + " | ".join(DETS) + " |"); W("|---|" + "---|" * len(DETS))
    for lb in labels:
        W(f"| {lb} | " + " | ".join(fmt(P[lb][d][0]) for d in DETS) + " |")
    if a.note:
        W("\n## Compute\n"); W(a.note + "\n")
    if a.reading:
        W("\n" + Path(a.reading).read_text())
    (dest / "velnis.md").write_text("\n".join(L))
    print("wrote", dest / "velnis.md", "dprev", d_prev, "dform", d_form, "dpow", dpow)


if __name__ == "__main__":
    main()
