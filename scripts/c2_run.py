#!/usr/bin/env python
"""C2 fault-injection runner (design: research/phase3/stage4/C2_DESIGN.md).  One job = one world (drive, seed); output = results.jsonl (one cell per line).

  python scripts/c2_run.py --out runs/x --mode pilot    --seeds 0 1   --assets <dir with R_table.csv + resid_dev__*.npz>
  python scripts/c2_run.py --out runs/x --mode baseline --seeds 2 3 4 5 6 7
  python scripts/c2_run.py --out runs/x --mode g0match  --seeds 0 1      # white Gaussian truth noise = filter R (G0 world), baseline only
  --drives 0 3 5 : index subset of the sorted drive list (job sharding); --smoke : first 2 drives, 600 s, 1 seed
Data: $COAST_RAW / $COAST_DERIVED as for scripts/g0.py (dev set only; the confirmation set is never touched)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, json, platform, sys, time, traceback
from multiprocessing import Pool, TimeoutError as mp_TimeoutError
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from coast import c2

POOL = None; RCAL = None


def init_worker(assets):
    global POOL, RCAL
    POOL = c2.load_noise_pool(assets); RCAL = c2.load_R(os.path.join(assets, "R_table.csv"))


def plan_formal():
    """Pre-registered formal plan (C2_DESIGN s12.9).  Per world: baseline (cal, cons, rstar, cal_ng, rstar_ng); every grid level at cal; rstar for the top two levels of
    each class; cons for the top level; gate-off controls (cal_ng for all rscale / lever levels, rstar_ng for their top two)."""
    plan = [(c2.fault(), ["cal", "cons", "rstar", "cal_ng", "rstar_ng"])]
    for cls, (_, vals) in c2.FAULT_GRID.items():
        for i, v in enumerate(vals):
            st = ["cal"]
            if i >= len(vals) - 2:
                st.append("rstar")
            if i == len(vals) - 1:
                st.append("cons")
            if cls in ("rscale", "lever"):
                st.append("cal_ng")
                if i >= len(vals) - 2:
                    st.append("rstar_ng")
            plan.append((c2.fault(cls, v), st))
    return plan


def make_plan(mode):
    base = c2.fault()
    if mode == "formal":
        return plan_formal()
    if mode == "repilot":      # small re-pilot after the review round-1 corrections (runs/c2_repilot_20261025)
        gs = ["cal", "rstar", "cal_ng", "rstar_ng"]
        return [(base, gs), (c2.fault("biasdrift", 1), ["cal"]), (c2.fault("lever", 16.0), gs), (c2.fault("rscale", 4.0), gs), (c2.fault("yaw90", 1), ["cal"])]
    if mode == "dryrun":       # tiny Kaggle smoke test before the formal kernels: 1 drive, 1 seed, 5 cells covering fork files, gate-off, biasdrift window, rstar
        return [(base, ["cal", "rstar"]), (c2.fault("biasdrift", 1), ["cal"]), (c2.fault("rscale", 4.0), ["cal_ng"]), (c2.fault("yaw90", 1), ["cal"])]
    if mode == "repilot_null":  # extra fault-free seeds to calibrate / check the paired (seed-pair) thresholds
        return [(base, ["cal"])]
    if mode == "pilot":      # legacy (levels as of the 2026-10-24 pilot; biasdrift now takes the Q-multiple grid)
        fl = c2.pilot_faults(); top = {f["label"] for f in c2.pilot_faults(top_only=True)}
        return [(base, ["cal", "cons", "rstar"])] + [(f, ["cal", "rstar"] + (["cons"] if f["label"] in top else [])) for f in fl]
    if mode == "baseline":
        return [(base, ["cal", "cons", "rstar", "cal_ng", "rstar_ng"])]
    if mode == "g0match":
        return [(base, ["cal"])]
    raise ValueError(mode)


def job(a):
    drv, seed, mode, tend, donor_rule = a
    t = time.time()
    try:
        ph = c2.pick_phone(drv)
        out = c2.run_world(drv, ph, seed, make_plan(mode), pool=POOL, rcal=RCAL, tend=tend, noise="gauss" if mode == "g0match" else "boot", donor_rule=donor_rule)
        forks = {}
        for r in out:
            r["mode"] = mode; r["phone"] = ph
            fa = r.pop("fork_arr", None)
            if fa is not None:
                key = f"{r['label']}@{r['setting']}"; forks[key] = fa; r["fork_key"] = key
        return dict(drive=drv, seed=seed, secs=time.time() - t, cells=out, forks=forks)
    except Exception:
        return dict(drive=drv, seed=seed, secs=time.time() - t, error=traceback.format_exc())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--assets", required=True)
    ap.add_argument("--mode", choices=["pilot", "baseline", "g0match", "formal", "repilot", "repilot_null", "dryrun"], default="pilot")
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1]); ap.add_argument("--drives", type=int, nargs="*")
    ap.add_argument("--workers", type=int, default=4); ap.add_argument("--tend", type=float, default=1500.0)
    ap.add_argument("--donor-rule", choices=["rng", "balanced"], default="balanced"); ap.add_argument("--raw"); ap.add_argument("--derived"); ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--max-hours", type=float, default=0.0, help="soft deadline: stop waiting for new worlds after this many hours; finished worlds are already on disk (per-world flush)")
    a = ap.parse_args()
    if a.raw: os.environ["COAST_RAW"] = a.raw
    if a.derived: os.environ["COAST_DERIVED"] = a.derived
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    drives = c2.list_drives()
    if a.drives is not None and len(a.drives):
        drives = [drives[i] for i in a.drives]
    seeds = a.seeds; tend = a.tend
    if a.smoke:
        drives = drives[:2]; seeds = seeds[:1]; tend = 600.0
    print(f"python {platform.python_version()} drives {len(drives)} seeds {seeds} mode {a.mode} tend {tend} workers {a.workers}", flush=True)
    jobs = [(d, s, a.mode, tend, a.donor_rule) for d in drives for s in seeds]
    t0 = time.time(); nerr = 0; ncell = 0
    with open(out / "results.jsonl", "w") as fo, Pool(a.workers, initializer=init_worker, initargs=(a.assets,)) as pool:
        it = pool.imap_unordered(job, jobs, chunksize=1); i = -1
        while True:
            try:
                left = (a.max_hours * 3600 - (time.time() - t0)) if a.max_hours > 0 else None
                if left is not None and left <= 0:
                    raise TimeoutError
                r = it.next(timeout=left) if left is not None else next(it); i += 1
            except StopIteration:
                break
            except (TimeoutError, mp_TimeoutError):
                print(f"DEADLINE: {a.max_hours} h reached after {i+1}/{len(jobs)} worlds; unfinished worlds dropped (their cells are NOT in results.jsonl)", flush=True); nerr += 1; pool.terminate(); break
            if "error" in r:
                nerr += 1; print("ERROR", r["drive"], r["seed"], r["error"], flush=True); continue
            if r["forks"]:      # per-fork records of this world: forks/<drive>_s<seed>.npz, one array per '<label>@<setting>', columns = cols
                (out / "forks").mkdir(exist_ok=True)
                np.savez_compressed(out / "forks" / f"{r['drive']}_s{r['seed']}.npz", cols=np.array(c2.FORK_COLS), **r["forks"])
            for c in r["cells"]:
                if "fork_key" in c:
                    c["fork_file"] = f"forks/{r['drive']}_s{r['seed']}.npz"
                fo.write(json.dumps(c) + "\n")
            fo.flush(); ncell += len(r["cells"])
            print(f"  job {i+1}/{len(jobs)} {r['drive']} s{r['seed']} {r['secs']:.0f}s cells {len(r['cells'])}  elapsed {time.time()-t0:.0f}s", flush=True)
    print(f"done: {ncell} cells, {nerr} job errors, wall {time.time()-t0:.0f}s", flush=True)
    sys.exit(1 if nerr else 0)


if __name__ == "__main__":
    main()
