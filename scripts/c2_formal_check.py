#!/usr/bin/env python
"""Merge the downloaded formal-run kernel outputs into one run directory and check completeness (verify-effect for the C2 formal run).
  python scripts/c2_formal_check.py --out runs/c2_formal_20261025/merged --formal K1 K2 K3 --baseline K4
Each K = a kernel output directory containing c2_out/results.jsonl and c2_out/forks/.  Writes <out>/results_formal.jsonl, <out>/results_base.jsonl, <out>/forks/, <out>/check.md."""
import argparse, json, shutil, sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from c2_run import plan_formal, make_plan
from coast import c2


def expected_cells(mode):
    plan = make_plan(mode)
    return sum(len(st) for _, st in plan), [(f["label"], s) for f, st in plan for s in st]


def merge(dirs, out, name):
    cells = []
    for d in dirs:
        f = Path(d) / "c2_out" / "results.jsonl"
        cells += [json.loads(l) for l in open(f) if l.strip()]
        fd = Path(d) / "c2_out" / "forks"
        if fd.exists():
            (out / "forks").mkdir(exist_ok=True)
            for p in fd.glob("*.npz"):
                shutil.copy2(p, out / "forks" / p.name)
    (out / name).write_text("\n".join(json.dumps(c) for c in cells) + "\n")
    return cells


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--formal", nargs="+", required=True); ap.add_argument("--baseline", nargs="*", default=[])
    ap.add_argument("--seeds-formal", type=int, nargs="+", default=[1000, 1001, 1002, 1003, 1004, 1005]); ap.add_argument("--seeds-base", type=int, nargs="+", default=[1006, 1007, 1008, 1009, 1010, 1011])
    ap.add_argument("--n-drives", type=int, default=17)
    a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    L = ["# C2 formal run: completeness check", ""]; bad = 0
    for name, dirs, mode, seeds in (("results_formal.jsonl", a.formal, "formal", a.seeds_formal), ("results_base.jsonl", a.baseline, "baseline", a.seeds_base)):
        if not dirs:
            continue
        cells = merge(dirs, out, name); n_exp, exp = expected_cells(mode)
        worlds = defaultdict(list)
        for c in cells:
            worlds[(c["drive"], c["seed"])].append(c)
        drives = sorted({d for d, _ in worlds}); want = {(d, s) for d in drives for s in seeds}
        L += [f"## {mode}", f"- cells {len(cells)}; worlds {len(worlds)} (expected {a.n_drives} drives x {len(seeds)} seeds = {a.n_drives * len(seeds)}); drives seen {len(drives)}; missing worlds {sorted(want - set(worlds))[:10]}; unexpected {sorted(set(worlds) - want)[:10]}",
              f"- cells per world expected {n_exp}; observed min/median/max {min(map(len, worlds.values()))}/{int(np.median([len(v) for v in worlds.values()]))}/{max(map(len, worlds.values()))}"]
        short = []
        for k, v in sorted(worlds.items()):
            have = Counter((c["label"], c["setting"]) for c in v if not c.get("failed")); failed = {c["label"] for c in v if c.get("failed")}
            miss = [e for e in exp if have[e] == 0 and e[0] not in failed]
            if miss:
                short.append((k, len(miss), miss[:3]))
        L.append(f"- worlds with cells missing that are not explained by a fault-cell init failure: {len(short)} {short[:5]}")
        nfail = sum(1 for c in cells if c.get("failed")); nbasefail = sum(1 for c in cells if c.get("failed") and c["label"] == "base")
        L.append(f"- failed-init cells {nfail} (of which fault-free baseline {nbasefail})")
        miss_forks = [c["fork_file"] for c in cells if c.get("fork_file") and not (out / c["fork_file"]).exists()]
        L.append(f"- cells whose fork file is missing: {len(miss_forks)}")
        bad += len(want - set(worlds)) + len(short) + len(miss_forks)
        L.append("")
    L.append(f"RESULT: {'COMPLETE' if bad == 0 else 'INCOMPLETE (' + str(bad) + ' problems)'}")
    (out / "check.md").write_text("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
