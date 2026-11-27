#!/usr/bin/env python
"""POST HOC -- not part of C2 §12 preregistration.  Full-scale runner for the 'other detectors' analysis (C2 supplementary item 2 at full scale).
Per world (drive, seed): the fault-free baseline and (seeds 1000-1005) ALL 38 grid levels of c2.FAULT_GRID, R = cal, gate on, binned resampler, regular synthetic IMU
(exactly the C2 formal pipeline; c2_supp_lib.run_filter_ex records the innovation series).  Seeds 1006-1011: baseline only (threshold calibration).  No forks.
Output: <out>/results.jsonl (one line per cell: detector statistics of both windows).  Resumable: finished (drive, seed) jobs are skipped."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, json, sys, time, traceback
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c2_supp_lib as S
import c2_detectors_lib as D
from coast import c2

FAULT_SEEDS = (1000, 1001, 1002, 1003, 1004, 1005)
BASE_SEEDS = (1006, 1007, 1008, 1009, 1010, 1011)
POOL = None; RCAL = None; TOFF = None


def init_worker(assets, toff):
    global POOL, RCAL, TOFF
    POOL = c2.load_noise_pool(assets); RCAL = c2.load_R(os.path.join(assets, "R_table.csv")); TOFF = toff


def plan(seed):
    if seed in BASE_SEEDS:
        return [c2.fault()]
    return [c2.fault()] + [c2.fault(cls, v) for cls, (_, vals) in c2.FAULT_GRID.items() for v in vals]


def job(a):
    drv, seed, tend = a
    t = time.time()
    try:
        w = c2.make_world(drv, c2.pick_phone(drv), seed, pool=POOL, rcal=RCAL, tend=tend, noise="boot", t_off=TOFF[drv], donor_rule="balanced")
        out = []
        for flt in plan(seed):
            prep = S.prepare_ex(w, flt, resampler="bin")
            if not prep["ok"]:
                out.append(dict(drive=drv, seed=seed, label=flt["label"], cls=flt["cls"], donor=w.donor, failed=True)); continue
            run = S.run_filter_ex(prep, 1.0, forks=False)
            det = {"init": D.all_detectors(run["series"], run["t_stat0"]), "bias": D.all_detectors(run["series"], run["t_eff0"])}
            out.append(dict(drive=drv, seed=seed, label=flt["label"], cls=flt["cls"], val=flt["val"], donor=w.donor, det=det, nis_formal=run["stats"]["nis_mean"],
                            nis_formal_bias=run["stats_win"]["bias"]["nis_mean"], n_upd=int(len(run["series"]["t"]))))
        return dict(drive=drv, seed=seed, secs=time.time() - t, cells=out)
    except Exception:
        return dict(drive=drv, seed=seed, secs=time.time() - t, error=traceback.format_exc())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--assets", required=True); ap.add_argument("--toff", required=True)
    ap.add_argument("--seeds", type=int, nargs="+", default=list(FAULT_SEEDS + BASE_SEEDS)); ap.add_argument("--drives", type=int, nargs="*")
    ap.add_argument("--workers", type=int, default=4); ap.add_argument("--tend", type=float, default=1500.0)
    ap.add_argument("--raw"); ap.add_argument("--derived")
    a = ap.parse_args()
    if a.raw: os.environ["COAST_RAW"] = a.raw
    if a.derived: os.environ["COAST_DERIVED"] = a.derived
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True); fn = out / "results.jsonl"
    drives = c2.list_drives()
    if a.drives:
        drives = [drives[i] for i in a.drives]
    done = set()
    if fn.exists():
        for l in open(fn):
            if l.strip():
                r = json.loads(l); done.add((r["drive"], r["seed"]))
    jobs = [(d, s, a.tend) for d in drives for s in a.seeds if (d, s) not in done]
    # a job's cells are written together at the end, but the 'done' marker is a cell with label 'base' written last -> order cells so base is last
    print(f"drives {len(drives)} seeds {a.seeds} jobs {len(jobs)} (skipped {len(done)}) workers {a.workers}", flush=True)
    t0 = time.time(); nerr = 0; toff = json.load(open(a.toff))
    with open(fn, "a") as fo, Pool(a.workers, initializer=init_worker, initargs=(a.assets, toff)) as pool:
        for i, r in enumerate(pool.imap_unordered(job, jobs, chunksize=1)):
            if "error" in r:
                nerr += 1; print("ERROR", r["drive"], r["seed"], r["error"], flush=True); continue
            for c in sorted(r["cells"], key=lambda c: c["label"] == "base"):
                fo.write(json.dumps(c) + "\n")
            fo.flush()
            print(f"  job {i+1}/{len(jobs)} {r['drive']} s{r['seed']} {r['secs']:.0f}s cells {len(r['cells'])} elapsed {time.time()-t0:.0f}s", flush=True)
    print(f"done: {nerr} job errors, wall {time.time()-t0:.0f}s", flush=True)
    sys.exit(1 if nerr else 0)


if __name__ == "__main__":
    main()
