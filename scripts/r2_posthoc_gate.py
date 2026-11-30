# POST HOC (after the Run 2 results were seen; not part of the frozen analysis). Descriptive only.
# Share of position updates skipped by the innovation gate, per fault level, paired with the same-world fault-free run (calibrated R, gate on, init window).
# Usage: python -I scripts/r2_posthoc_gate.py [--summaries data/exp2_run_summaries.csv.gz] > results/recomputed/gate_rejections.txt
# (the shipped results/exp2/posthoc_20261128/gate_rejections.txt was made from the world files with the same selection: fault worlds, setting cal, gate on, statistics window "init")
import argparse, collections, statistics as st, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from coast import summaries as S
ap = argparse.ArgumentParser(); ap.add_argument("--summaries", default=str(Path(__file__).resolve().parents[1] / "data/exp2_run_summaries.csv.gz")); args = ap.parse_args()
rows = collections.defaultdict(dict)   # world -> label -> (n_upd, n_rej)
for r in S.read_runs(args.summaries, with_bank=False):
    if r["setting"] != "cal" or r["failed"] or not 3003 <= r["seed"] <= 3008:
        continue
    s = r["stats_win"]["init"]; rows[(r["drive"], r["seed"])][r["label"]] = (int(s["n_upd"]), int(s["n_rej"]))
labels = ["base"] + [l for l in ["delay:0.1","delay:0.2","delay:0.3","delay:0.5","lever:0.5","lever:1","lever:2","lever:4","lever:8","lever:16","offset:16","colorR:5","colorR:120","qscale:0.1","qscale:0.3","qscale:3","qscale:10","rscale:0.5","rscale:1.5","rscale:2.5","rscale:4","biasdrift:1","biasdrift:3","biasdrift:6","biasdrift:16","gap:0.5","gap:1","gap:2","gap:4","transpose:1","yaw90:1","delay:0.001","biasdrift_late:6","biasdrift_late:16"]]
print(len(rows), "fault worlds")
print("label | mean rej share | mean paired diff vs base | worlds with more rejections | max diff")
for lab in labels:
    sh, d = [], []
    for w, m in rows.items():
        if lab not in m or "base" not in m: continue
        u, j = m[lab]; ub, jb = m["base"]
        a = j / (u + j); b = jb / (ub + jb); sh.append(a); d.append(a - b)
    print(f"{lab:13s} | {st.mean(sh):.4f} | {st.mean(d):+.4f} | {sum(x > 0 for x in d)}/{len(d)} | {max(d):+.4f}")
