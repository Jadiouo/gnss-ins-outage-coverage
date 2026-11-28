# POST HOC (after the Run 2 results were seen; not part of the frozen analysis). Descriptive only.
# Share of position updates skipped by the innovation gate, per fault level, paired with the same-world fault-free run (calibrated R, gate on, init window).
# Usage: .venv/bin/python -I scripts/r2_posthoc_gate.py > runs/r2_posthoc_20261128/gate_rejections.txt
import json, glob, collections, statistics as st
rows = collections.defaultdict(dict)   # world -> label -> (n_upd, n_rej)
for f in sorted(glob.glob("runs/r2_formal_20261128/worlds/*_s300[3-8].jsonl")):
    for line in open(f):
        r = json.loads(line)
        if r.get("setting") != "cal" or not r.get("gate", True) or "stats" not in r: continue
        s = r["stats"]; rows[r["world"]][r["label"]] = (s["n_upd"], s["n_rej"])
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
