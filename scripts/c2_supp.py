#!/usr/bin/env python
"""EXPLORATORY / post hoc -- not part of C2 §12 preregistration.  Runner for the C2 supplementary re-runs (items 1, 2, 4); item 3 needs no re-run (c2_supp_analyze.py).
Parts (one job = one world (drive, seed)):
  det    item 2: cal, binned, regular IMU; baseline (no forks) and, for --fault-seeds, the fault cells of DET_CELLS; stores the detector statistics of both windows.
  gap    item 1: cal, integral-preserving resampler (resamp.resample_integral, gyro), regular IMU; baseline + gap 0.5/1/2/4 s with forks.  Binned counterpart = the
         stored formal results (same worlds), plus a binned baseline rerun (part det with --forks) as the reproduction check.
  irr    item 4: baseline with IRREGULARLY stamped synthetic IMU (gyro 19/20 ms ~51.9 Hz, accel 16/17 ms ~61 Hz), once with the binned and once with the integral
         resampler, with forks.
  gapirr item 1 on irregular-stamp IMU: baseline + gap 0.5/1/2/4 s, binned AND integral resampler, with forks.
  repro  reproduction check: the baseline cal cell with binned resampler + forks, compared with runs/c2_formal_20261025 in the analysis.
Outputs: <out>/results_<part>.jsonl and <out>/forks_<part>/<drive>_s<seed>_<tag>.npz.  The code under src/coast is not touched (wrappers in c2_supp_lib.py)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, json, sys, time, traceback
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import c2_supp_lib as L
from coast import c2

DET_CELLS = [("lever", 8.0), ("lever", 16.0), ("offset", 16.0), ("biasdrift", 3), ("biasdrift", 6), ("biasdrift", 16), ("gap", 4.0), ("rscale", 4.0),
             ("colorR", 5.0), ("qscale", 0.3), ("delay", 0.5), ("yaw90", 1), ("transpose", 1)]
GAP_CELLS = [("gap", 0.5), ("gap", 1.0), ("gap", 2.0), ("gap", 4.0)]
POOL = None; RCAL = None; TOFF = None


def init_worker(assets, toff):
    global POOL, RCAL, TOFF
    POOL = c2.load_noise_pool(assets); RCAL = c2.load_R(os.path.join(assets, "R_table.csv")); TOFF = toff


def cell(prep, resampler, irregular, run, tag):
    w, flt = prep["w"], prep["flt"]; fk = run["forks"]; ef = [f for f in fk if f["in_eff"]]
    det = {"init": L.detector_values(run["series"], run["t_stat0"]), "bias": L.detector_values(run["series"], run["t_eff0"])}
    return dict(drive=w.drv, seed=w.seed, t_off=w.t_off, cls=flt["cls"], val=flt["val"], label=flt["label"], setting="cal", donor=w.donor, resampler=resampler,
                irregular=irregular, tag=tag, init=prep["init"], stats=run["stats"], stats_win=run["stats_win"], det=det, nfork=len(fk),
                cov={T: c2.coverage(fk, T) for T in c2.KEEP_T}, cov_eff={T: c2.coverage(ef, T) for T in c2.KEEP_T}, nfork_eff=len(ef),
                n_upd=int(len(run["series"]["t"])))


def job(a):
    drv, seed, part, tend, fault_seed = a
    t = time.time()
    try:
        ph = c2.pick_phone(drv); toff = TOFF[drv]
        w = c2.make_world(drv, ph, seed, pool=POOL, rcal=RCAL, tend=tend, noise="boot", t_off=toff, donor_rule="balanced")
        out = []; forks = {}
        plan = []          # (fault, resampler, irregular, forks)
        if part == "det":
            plan = [(c2.fault(), "bin", False, False)]
            if fault_seed:
                plan += [(c2.fault(c, v), "bin", False, False) for c, v in DET_CELLS]
        elif part == "repro":
            plan = [(c2.fault(), "bin", False, True)]
        elif part == "gap":
            plan = [(c2.fault(), "integral", False, True)] + [(c2.fault(c, v), "integral", False, True) for c, v in GAP_CELLS]
        elif part == "gapirr":      # item 1 on the irregular-stamp IMU: gap cells, binned vs integral resampler (apples-to-apples, see supp.md)
            L.make_irregular(w, seed)
            plan = [(f, rs, True, True) for rs in ("bin", "integral") for f in [c2.fault()] + [c2.fault(c, v) for c, v in GAP_CELLS]]
        elif part == "irr":
            L.make_irregular(w, seed)
            plan = [(c2.fault(), "bin", True, True), (c2.fault(), "integral", True, True)]
        stamp = None
        if part in ("irr", "gapirr"):
            stamp = dict(gyro=L.stamp_stats(w.G0[:, 0] / 1e3), acc=L.stamp_stats(w.A0[:, 0] / 1e3))
        for flt, rs, irr, fk in plan:
            prep = L.prepare_ex(w, flt, resampler=rs)
            tag = f"{part}_{rs}"
            if not prep["ok"]:
                out.append(dict(drive=drv, seed=seed, label=flt["label"], resampler=rs, irregular=irr, tag=tag, failed=True, init=prep["init"])); continue
            run = L.run_filter_ex(prep, 1.0, forks=fk)
            c = cell(prep, rs, irr, run, tag)
            if stamp:
                c["stamp"] = stamp
            if fk:
                key = f"{c['label']}@{tag}"; forks[key] = run["fork_arr"]; c["fork_key"] = key
            out.append(c)
        return dict(drive=drv, seed=seed, secs=time.time() - t, cells=out, forks=forks)
    except Exception:
        return dict(drive=drv, seed=seed, secs=time.time() - t, error=traceback.format_exc())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--assets", required=True); ap.add_argument("--toff", required=True, help="json drive -> t_off (from the formal results)")
    ap.add_argument("--part", choices=["det", "gap", "gapirr", "irr", "repro"], required=True)
    ap.add_argument("--seeds", type=int, nargs="+", required=True); ap.add_argument("--fault-seeds", type=int, nargs="*", default=[], help="det only: seeds that also run the fault cells")
    ap.add_argument("--drives", type=int, nargs="*"); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--tend", type=float, default=1500.0)
    ap.add_argument("--raw"); ap.add_argument("--derived")
    a = ap.parse_args()
    if a.raw: os.environ["COAST_RAW"] = a.raw
    if a.derived: os.environ["COAST_DERIVED"] = a.derived
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    drives = c2.list_drives()
    if a.drives:
        drives = [drives[i] for i in a.drives]
    toff = json.load(open(a.toff))
    jobs = [(d, s, a.part, a.tend, s in a.fault_seeds) for d in drives for s in a.seeds]
    print(f"part {a.part} drives {len(drives)} seeds {a.seeds} jobs {len(jobs)} workers {a.workers}", flush=True)
    t0 = time.time(); nerr = 0
    with open(out / f"results_{a.part}.jsonl", "a") as fo, Pool(a.workers, initializer=init_worker, initargs=(a.assets, toff)) as pool:
        for i, r in enumerate(pool.imap_unordered(job, jobs, chunksize=1)):
            if "error" in r:
                nerr += 1; print("ERROR", r["drive"], r["seed"], r["error"], flush=True); continue
            if r["forks"]:
                (out / f"forks_{a.part}").mkdir(exist_ok=True)
                np.savez_compressed(out / f"forks_{a.part}" / f"{r['drive']}_s{r['seed']}.npz", cols=np.array(c2.FORK_COLS), **r["forks"])
                for c in r["cells"]:
                    if "fork_key" in c:
                        c["fork_file"] = f"forks_{a.part}/{r['drive']}_s{r['seed']}.npz"
            for c in r["cells"]:
                fo.write(json.dumps(c) + "\n")
            fo.flush()
            print(f"  job {i+1}/{len(jobs)} {r['drive']} s{r['seed']} {r['secs']:.0f}s cells {len(r['cells'])} elapsed {time.time()-t0:.0f}s", flush=True)
    print(f"done part {a.part}: {nerr} job errors, wall {time.time()-t0:.0f}s", flush=True)
    sys.exit(1 if nerr else 0)


if __name__ == "__main__":
    main()
