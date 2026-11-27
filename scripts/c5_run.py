#!/usr/bin/env python
"""C5 stage-1 runner (design: research/phase3/stage5/C5_DESIGN.md).  One job = one world (drive, seed); output = results.jsonl (one cell per line, no fork files).

  formal    seeds 1000-1005: b1 (14 cells: baseline + 13 levels) and A's filter on 5 of them (rho).  REFUSES to start unless the freeze manifest verifies.
  baseline  seeds 1006-1011: b1 baseline only (threshold calibration).  Same freeze requirement.
  regress   P1 regression on the stored C2 baseline (seed from --ref): same-process bitwise + stored-C2 tolerance + window offset.  Writes regress.json.
  smoke     one cell (baseline, filters A and b1) for pipeline checks and timing; seed must lie OUTSIDE 1000-1011.

  python -I scripts/c5_run.py --mode smoke --out runs/c5_smoke --resid-dir runs/wls_20261024/out2/wls_out --rtable runs/r_est_20261024/R_table.csv --seeds 5000 --drives 0
Data: $COAST_RAW / $COAST_DERIVED as for scripts/c2_run.py (GSDC 2020 development set only; no confirmation or competition data)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, glob, json, platform, sys, time, traceback
from multiprocessing import Pool, TimeoutError as mp_TimeoutError
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
from coast import c2, c3_freeze as FZ, c5_b1 as B

FORMAL_SEEDS = tuple(range(1000, 1006)); BASELINE_SEEDS = tuple(range(1006, 1012))
POOL = None; RCAL = None


def pool_arrays(d):
    """{'<drive>__<phone>': e_span array} of the dev-set noise pool in directory d (bundle resid_dev_espan.npz or per-file resid_dev__*.npz)."""
    b = os.path.join(d, "resid_dev_espan.npz")
    if os.path.exists(b):
        z = np.load(b); return {k: z[k] for k in z.files}
    return {os.path.basename(f)[len("resid_dev__"):-len(".npz")]: np.load(f)["e_span"] for f in sorted(glob.glob(os.path.join(d, "resid_dev__*.npz")))}


def init_worker(resid_dir, rtable):
    global POOL, RCAL
    POOL = B.pool_from_arrays(pool_arrays(resid_dir)); RCAL = c2.load_R(rtable)


def plan_for(mode):
    return {"formal": B.plan_formal, "baseline": B.plan_baseline, "smoke": B.plan_smoke}[mode]()


def job(a):
    drv, seed, mode, tend = a
    t = time.time()
    try:
        ph = c2.pick_phone(drv)
        out = B.run_world_c5(drv, ph, seed, plan_for(mode), pool=POOL, rcal=RCAL, tend=tend)
        for r in out:
            r.pop("fork_arr", None); r["mode"] = mode; r["phone"] = ph
        return dict(drive=drv, seed=seed, secs=time.time() - t, cells=out)
    except Exception:
        return dict(drive=drv, seed=seed, secs=time.time() - t, error=traceback.format_exc())


def check_freeze(a, resid_dir):
    """Formal modes only: manifest sha256 given and every listed file matches; noise-pool digest equals the frozen one."""
    if not a.manifest_sha:
        sys.exit("REFUSED: --manifest-sha (the sha256 of the frozen manifest, recorded in PROGRESS.md at the freeze) is required for formal/baseline runs")
    mp = a.manifest or str(ROOT / "research/phase3/stage5/C5_FREEZE_MANIFEST.json")
    bad = FZ.verify(str(ROOT), mp, a.manifest_sha)
    m = json.load(open(mp)) if os.path.exists(mp) else {}
    if m.get("pool_digest") != B.pool_digest(pool_arrays(resid_dir)):
        bad.append("noise-pool digest differs from the frozen one")
    if bad:
        sys.exit("REFUSED: freeze manifest does not verify:\n  " + "\n  ".join(bad))
    print("freeze manifest verified", flush=True)


def run_regress(a, resid_dir, rtable):
    ref = json.load(open(a.ref)); seed = ref["seed"]
    init_worker(resid_dir, rtable)
    rows = []
    for drv, rd in ref["drives"].items():
        t = time.time(); r = B.regress_drive(drv, c2.pick_phone(drv), seed, rd, pool=POOL, rcal=RCAL, tend=a.tend); r["secs"] = time.time() - t; rows.append(r)
        print(f"  regress {drv}: bitwise {r['same_process_bitwise']} stored {r['stored_pass']} (max rel {r['stored_max_rel']:.1e}) offset {r['offset_ok']} {r['secs']:.0f}s", flush=True)
    out = dict(seed=seed, python=platform.python_version(), numpy=np.__version__, platform=platform.platform(), per_drive=rows, tol=B.REG_REL_TOL,
               checks=[dict(name="same_process_bitwise", **{"pass": all(r["same_process_bitwise"] for r in rows)}),
                       dict(name="stored_c2_within_tol", **{"pass": all(r["stored_pass"] for r in rows)}),
                       dict(name="offset_matches_stored", **{"pass": all(r["offset_ok"] for r in rows)})])
    Path(a.out).mkdir(parents=True, exist_ok=True); (Path(a.out) / "regress.json").write_text(json.dumps(out, indent=1) + "\n")
    ok = all(c["pass"] for c in out["checks"]); print("REGRESSION", "PASSED" if ok else "FAILED", flush=True); sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["formal", "baseline", "regress", "smoke"], required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--assets", help="directory with R_table.csv and resid_dev_espan.npz (Kaggle bundle); alternative to --resid-dir/--rtable")
    ap.add_argument("--resid-dir", default=str(ROOT / "runs/wls_20261024/out2/wls_out")); ap.add_argument("--rtable", default=str(ROOT / "runs/r_est_20261024/R_table.csv"))
    ap.add_argument("--seeds", type=int, nargs="+"); ap.add_argument("--drives", type=int, nargs="*"); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--tend", type=float, default=1500.0)
    ap.add_argument("--raw"); ap.add_argument("--derived"); ap.add_argument("--max-hours", type=float, default=0.0)
    ap.add_argument("--manifest", default=""); ap.add_argument("--manifest-sha", default=""); ap.add_argument("--ref", default=str(ROOT / "research/phase3/stage5/c5_regress_ref.json"))
    a = ap.parse_args()
    if a.raw: os.environ["COAST_RAW"] = a.raw
    if a.derived: os.environ["COAST_DERIVED"] = a.derived
    resid_dir = a.assets or a.resid_dir; rtable = os.path.join(a.assets, "R_table.csv") if a.assets else a.rtable
    if a.workers > 4:
        sys.exit("REFUSED: at most 4 workers")
    if a.mode == "regress":
        return run_regress(a, resid_dir, rtable)
    seeds = tuple(a.seeds) if a.seeds else {"formal": FORMAL_SEEDS, "baseline": BASELINE_SEEDS}.get(a.mode)
    if seeds is None:
        sys.exit("smoke needs --seeds")
    if a.mode == "smoke" and any(1000 <= s <= 1011 for s in seeds):
        sys.exit("REFUSED: smoke seeds must lie outside the formal seeds 1000-1011")
    if a.mode in ("formal", "baseline"):
        if set(seeds) != set(FORMAL_SEEDS if a.mode == "formal" else BASELINE_SEEDS):
            sys.exit("REFUSED: formal modes use exactly the pre-registered seeds")
        check_freeze(a, resid_dir)
    drives = c2.list_drives()
    if a.drives:
        drives = [drives[i] for i in a.drives]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    print(f"python {platform.python_version()} numpy {np.__version__} drives {len(drives)} seeds {seeds} mode {a.mode} workers {a.workers}", flush=True)
    jobs = [(d, s, a.mode, a.tend) for d in drives for s in seeds]
    t0 = time.time(); nerr = 0; ncell = 0
    with open(out / "results.jsonl", "w") as fo, Pool(a.workers, initializer=init_worker, initargs=(resid_dir, rtable)) as pool:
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
                print(f"DEADLINE: {a.max_hours} h reached after {i+1}/{len(jobs)} worlds; unfinished worlds dropped (the analysis will report INCOMPLETE)", flush=True); nerr += 1; pool.terminate(); break
            if "error" in r:
                nerr += 1; print("ERROR", r["drive"], r["seed"], r["error"], flush=True); continue
            for c in r["cells"]:
                fo.write(json.dumps(c) + "\n")
            fo.flush(); ncell += len(r["cells"])
            print(f"  job {i+1}/{len(jobs)} {r['drive']} s{r['seed']} {r['secs']:.0f}s cells {len(r['cells'])}  elapsed {time.time()-t0:.0f}s", flush=True)
    print(f"done: {ncell} cells, {nerr} job errors, wall {time.time()-t0:.0f}s", flush=True)
    sys.exit(1 if nerr else 0)


if __name__ == "__main__":
    main()
