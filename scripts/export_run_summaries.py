#!/usr/bin/env python
"""Write the per-run summaries of Experiment 2 (data/exp2_run_summaries.csv.gz).  Needs the per-world output of the simulation, which is not
released (it holds the per-update series and the noise-day dates), so this script is run by the author; it is shipped for the record.  The table it writes is not part of this
repository either: it is available from the author on request (the article says so), because its noise-day and seed columns, combined with the public noise-day rule in
src/coast/c2.py, identify the recording dates of the noise pool, which come from competition data.

    python -I scripts/export_run_summaries.py --run-dir <output directory of scripts/r2_run.py> --out data/exp2_run_summaries.csv.gz

What it does: reads every complete world with the frozen reader (scripts/r2_analyze.py), computes the statistic of every sequential check exactly as the frozen
analysis does (fill_seq: parameters from the calibration group), the run maxima of the monitor bank (scripts/r2_posthoc_bank.py), and writes one row per run.
Trajectories are numbered T01 to T17 and noise days 1 to 8 in the sort order of the original recording names and dates.  Nothing of the per-update series is written.
"""
import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from coast import r2_analysis as R                       # noqa: E402
from coast import summaries as S                         # noqa: E402


def load_module(name, rel):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", default=str(ROOT / "data" / "exp2_run_summaries.csv.gz"))
    a = ap.parse_args()
    fz = load_module("r2_analyze_frozen", "scripts/r2_analyze.py")
    bank_mod = load_module("r2_posthoc_bank_mod", "scripts/r2_posthoc_bank.py")
    t0 = time.time()
    runs, meta = fz.load_r2(a.run_dir, log=lambda s: print(s, flush=True), keep_seq_settings=("cal",), keep_forks_settings=())
    print(f"loaded {len(runs)} runs from {meta['n_complete']} worlds ({time.time() - t0:.0f}s); incomplete: {len(meta['incomplete'])}", flush=True)
    idx = R.RunIndex(runs)
    # recorded fields of every cell (run mode, noise kind, phone model, window offset, gate, number of updates): read from the .jsonl of the world
    meta = {}
    for stem in fz.world_stems(a.run_dir):
        for line in open(Path(a.run_dir) / "worlds" / f"{stem}.jsonl"):
            rec = json.loads(line)
            if not rec.get("failed"):
                meta[(rec["drive"], int(rec["seed"]), rec["label"], rec["setting"])] = {k: ("1" if rec.get(k) is True else "0" if rec.get(k) is False else rec.get(k)) for k in S.META_KEYS}
    for r in idx.runs:
        r["meta"] = meta.get((r["drive"], r["seed"], r["label"], r["setting"]))
    ctx = fz.Ctx(idx, B=10)
    print("sequence statistics:", fz.fill_seq(ctx), flush=True)
    # bank run maxima (position and speed NIS, both windows) for every run that has a series
    bank = {}
    for r in idx.runs:
        if r.get("seq") is None or r.get("failed"):
            continue
        b = {}
        for win in S.WINDOWS:
            w = R.seq_window(r["seq"], win)
            b[win] = dict(pos=bank_mod.run_max(w["y_pos"]), vel=bank_mod.run_max(w["y_vel"]), n=int(len(w["y_pos"])))
        bank[id(r)] = b
    drives = sorted({r["drive"] for r in idx.runs}); days = sorted({r["donor"] for r in idx.runs if r.get("donor")})
    tname = {d: f"T{i + 1:02d}" for i, d in enumerate(drives)}; dnum = {g: i + 1 for i, g in enumerate(days)}
    assert len(drives) == 17 and len(days) == 8, (len(drives), len(days))
    rows = []
    for r in idx.runs:
        o = S.flatten(r, bank.get(id(r)))
        o["trajectory"] = tname[o["trajectory"]]; o["noise_day"] = dnum.get(o["noise_day"])
        rows.append(o)
    rows.sort(key=lambda o: (o["seed"], o["trajectory"], o["setting"], o["label"]))

    def group_of(seed):
        return "fault" if seed in R.FAULT_SEEDS else "cal" if seed in R.CAL_SEEDS else "val" if seed in R.VAL_SEEDS else "other"
    cols = S.write_table(a.out, rows, group_of)
    print(f"wrote {a.out}: {len(rows)} rows, {len(cols)} columns ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
