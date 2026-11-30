#!/usr/bin/env python
"""Recompute the results of Experiment 2 from the per-run summaries and compare them with the shipped result files.

NEEDS THE PER-RUN SUMMARIES (data/exp2_run_summaries.csv.gz), which are NOT in the public repository: they are available from the author on request (the noise-day column, with the
public noise-day rule, identifies the recording dates of the noise pool; see data/README.md).  Without them the script stops with a message.  What can be rebuilt from the shipped
result files alone is listed in the README (tables and figures: scripts/make_tables.py, figures/make_figs_v14.py, figures/make_figs_v10_supp.py).

    python -I scripts/recompute_exp2.py [--summaries <file>] [--out-dir results/recomputed] [--skip-figures]

Steps (about 5 minutes on one core, under 3 GB of memory):
  1. the frozen analysis (scripts/r2_analyze.py, src/coast/r2_analysis.py, unchanged) is run on the runs read from data/exp2_run_summaries.csv.gz, with the same
     parameters (B = 10,000 resamples, registered seed sets).  Sections that need the per-update series or the fork arrays (dependence, jp, forks) and the file-based
     gates V1 and V2 are not recomputed; everything else is.
  2. the three post hoc programs (scripts/r2_posthoc_excess.py, r2_posthoc_bank.py, r2_posthoc_v14.py) and the innovation-gate shares (r2_posthoc_gate.py) are run on the same table;
  3. the tables (scripts/make_tables.py) and the figures (figures/make_figs_v14.py) are rebuilt from the recomputed files;
  4. every recomputed file is compared with the shipped one, leaf by leaf (scripts/compare_json.py); the tables are compared as text.
Exit code 0 when the largest absolute difference of every compared number is at most --tol (default 1e-12) and all tables are identical."""
import argparse
import importlib.util
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import numpy as np                                       # noqa: E402
from coast import r2_analysis as R                       # noqa: E402
from coast import summaries as S                         # noqa: E402
from compare_json import compare                         # noqa: E402

KEYS = ["B", "L", "P", "V6", "b0", "c0", "cfg", "d", "dcov", "det", "det_set", "fa_per_drive", "h4_fa", "hyp", "late_monitoring", "mech", "recipe", "registered",
        "seq", "v4", "v4_reverse", "verdict_overall", "x1"]
NOT_RECOMPUTED = {"dependence": "needs the per-update series", "jp": "needs the per-update series", "forks": "needs the fork arrays", "gates.V1": "needs the world files",
                  "gates.V2": "needs the per-update series", "run1": "Experiment 1 reference values (taken from the Experiment 1 result files)"}


def load_module(name, rel):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def recompute_frozen_analysis(summaries, log):
    fz = load_module("r2_analyze_frozen", "scripts/r2_analyze.py")
    runs = S.read_runs(summaries)
    for r in runs:                                       # V2 (series self-consistency) is not checkable here; the frozen analysis only needs it to be marked as passed
        r["v2"] = dict(ok=True, rel_mean_init=0.0, rel_mean_bias=0.0, max_rel_nispos_rows=0.0, max_rel_nisvel_rows=0.0, rel_rho=0.0)
    idx = R.RunIndex(runs)
    fz.fill_seq = lambda ctx: dict(done=True)            # the statistic of every sequential check is a column of the table
    for name in ("section_dependence", "section_jp", "section_forks"):
        setattr(fz, name, lambda *a, **k: dict(available=False))
    res = fz.compute_all(idx, B=R.BOOT_B, log=log, v0_drives=idx.drives)
    return json.loads(json.dumps(R.jsonable(res)))


def run(cmd, log):
    log("  $ " + " ".join(str(c) for c in cmd))
    p = subprocess.run([sys.executable, "-I"] + [str(c) for c in cmd], cwd=ROOT, capture_output=True, text=True)
    if p.returncode != 0:
        log(p.stdout[-2000:] + p.stderr[-2000:])
        raise SystemExit(f"failed: {cmd}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summaries", default=str(ROOT / "data/exp2_run_summaries.csv.gz")); ap.add_argument("--shipped", default=str(ROOT / "results/exp2"))
    ap.add_argument("--out-dir", default=str(ROOT / "results/recomputed")); ap.add_argument("--tol", type=float, default=1e-12); ap.add_argument("--skip-figures", action="store_true")
    a = ap.parse_args()
    if not Path(a.summaries).exists():
        print(f"The per-run summaries {a.summaries} are not in this repository; they are available from the author on request (see data/README.md).\n"
              "Without them the results cannot be recomputed here. To rebuild the tables and figures from the shipped result files, see the README.")
        return 3
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True); shipped = Path(a.shipped)
    t0 = time.time()
    log = lambda s: print(f"[{time.time() - t0:6.0f}s] {s}", flush=True)
    log("1. frozen analysis on the per-run summaries")
    res = recompute_frozen_analysis(a.summaries, lambda s: None)
    (out / "result_r2.json").write_text(json.dumps(res, indent=1) + "\n")
    log("2. post hoc programs")
    for script, sub in (("r2_posthoc_excess.py", "posthoc_20261128"), ("r2_posthoc_bank.py", "posthoc_20261128"), ("r2_posthoc_v14.py", "posthoc_20261130")):
        run([ROOT / "scripts" / script, "--summaries", a.summaries, "--out-dir", out / sub] + (["--frozen-result", shipped / "result_r2.json"] if script != "r2_posthoc_bank.py" else []), log)
    p = subprocess.run([sys.executable, "-I", str(ROOT / "scripts/r2_posthoc_gate.py"), "--summaries", a.summaries], cwd=ROOT, capture_output=True, text=True)
    (out / "gate_rejections.txt").write_text(p.stdout)
    log("3. tables and figures")
    run([ROOT / "scripts/make_tables.py", "--result", out / "result_r2.json", "--excess", out / "posthoc_20261128/excess_flags.json", "--bank", out / "posthoc_20261128/bank_flags.json",
         "--v14", out / "posthoc_20261130/posthoc_v14.json", "--out-dir", out / "tables"], log)
    run([ROOT / "scripts/make_tables.py", "--results-dir", shipped, "--out-dir", out / "tables_from_shipped"], log)
    if not a.skip_figures:
        run([ROOT / "figures/make_figs_v14.py", "--results-dir", out, "--out-dir", out / "figures"], log)
        run([ROOT / "figures/make_figs_v10_supp.py", "--results-dir", out, "--report", shipped / "report_r2.md", "--out-dir", out / "figures"], log)
    log("4. comparison with the shipped files")
    bad = 0
    shp = json.load(open(shipped / "result_r2.json"))
    for k in ("V1", "V2"):                               # not recomputable
        shp["gates"].pop(k, None); res["gates"].pop(k, None)
    rows = compare(res, shp, KEYS + ["gates"], a.tol)
    pairs = [("result_r2.json (frozen analysis; 23 sections + gates V0, V3, V5)", rows)]
    for f, name in (("posthoc_20261128/excess_flags.json", "excess_flags.json"), ("posthoc_20261128/bank_flags.json", "bank_flags.json"), ("posthoc_20261130/posthoc_v14.json", "posthoc_v14.json")):
        A, B = json.load(open(out / f)), json.load(open(shipped / f))
        drop = {"date"} if "v14" in f else {"spec_time"} if "bank" in f else set()
        for d in drop:
            A.pop(d, None); B.pop(d, None)
        pairs.append((name, compare(A, B, sorted(set(A) & set(B)), a.tol)))
    nleaf, mx = 0, 0.0
    for name, rws in pairs:
        n = sum(o["n"] for o in rws.values()); m = max(o["max"] for o in rws.values())
        b = sum(o["bad"] + len(o["only_a"]) + len(o["only_b"]) + len(o["shape"]) for o in rws.values())
        log(f"   {name:70s} leaves {n:7d}  max |diff| {m:.2e}  not equal within tol: {b}")
        for k, o in rws.items():
            for e in (o["examples"] + o["only_a"][:2] + o["only_b"][:2] + o["shape"][:2])[:3]:
                log(f"       {e[:160]}")
        nleaf += n; mx = max(mx, m); bad += b
    same = 0
    for f in sorted((out / "tables").glob("*.md")):
        ok = f.read_text() == (out / "tables_from_shipped" / f.name).read_text()
        same += int(ok); bad += (not ok)
        log(f"   table {f.name:10s} {'identical to the table built from the shipped files' if ok else 'DIFFERENT'}")
    if not a.skip_figures:
        from PIL import Image, ImageChops
        import matplotlib.font_manager as fm
        have_font = "Liberation Sans" in {f.name for f in fm.fontManager.ttflist}
        nf = nd = 0
        for f in sorted((out / "figures").glob("*.png")):
            old = ROOT / "figures" / f.name
            if not old.exists():
                continue
            A, B = Image.open(f).convert("RGB"), Image.open(old).convert("RGB")
            img_same = A.size == B.size and not ImageChops.difference(A, B).getbbox()
            nf += 1; nd += (not img_same)
        if have_font:
            bad += nd
            log(f"   figures: {nf} PNG files redrawn from the recomputed files, {nf - nd} pixel-identical to the shipped figures in figures/")
        else:
            log(f"   figures: {nf} PNG files redrawn; the font Liberation Sans is not installed, so the pixel comparison with the shipped figures is skipped ({nf - nd} happen to be identical)")
    g_ok = (out / "gate_rejections.txt").read_text() == (shipped / "posthoc_20261128/gate_rejections.txt").read_text()
    bad += (not g_ok)
    log(f"   gate_rejections.txt (share of updates skipped by the innovation gate)  {'identical to the shipped file' if g_ok else 'DIFFERENT'}")
    log(f"   not recomputed here: " + "; ".join(f"{k} ({v})" for k, v in NOT_RECOMPUTED.items()))
    ntab = len(list((out / "tables").glob("*.md")))
    log(f"SUMMARY: {nleaf} values compared, largest absolute difference {mx:.2e}, tables identical {same} of {ntab}, problems {bad}")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
