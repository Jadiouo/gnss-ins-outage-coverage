#!/usr/bin/env python
"""G0 synthetic gate, CI version (PLAN s0.1): one fork every `--every` s, all IMU traces x `--seeds` seeds, six criteria of WHITE_P3 s1.4.

  python scripts/g0.py --out runs/g0_x --workers 4                 # full: 25 traces x 4 seeds, every 10 s
  python scripts/g0.py --out /tmp/x --traces 2020-05-14-US-MTV-1/Pixel4 --seeds 1 --workers 1   # smoke
Data: --raw (default $COAST_RAW or $COAST_DATA/gsdc2020), --derived (default $COAST_DERIVED or $COAST_DATA/derived/gsdc2020)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, json, platform, sys, time
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
import scipy

from coast import gsdc, inject, gate, synth

KEEP_T = inject.REPORT_TS


def job(a):
    drv, ph, seed, kw = a
    t = time.time()
    kw = dict(kw)
    mount = synth.resolve_mount(kw.pop("mount", "portrait"), f"{drv}/{ph}/{seed}")   # reproducible per (trace, seed)
    try:
        r = inject.run_trace(drv, ph, seed, mount=mount, **kw)
    except Exception as e:     # recorded, reported, and fails the gate (never silently dropped)
        return dict(drv=drv, ph=ph, seed=seed, error=repr(e))
    forks = [dict(t=f["t"], tsince=f["tsince"], yaw_err=f["yaw_err"], rec={T: f["rec"][T] for T in KEEP_T if T in f["rec"]}) for f in r["forks"]]
    return dict(drv=drv, ph=ph, seed=seed, nis=r["nis"], yaw0=r["info"]["yaw_err0"], asd=r["info"]["align_sd"], ts=r["info"]["t_start"],
                forks=forks, secs=time.time() - t, mount=mount)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--raw"); ap.add_argument("--derived")
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--every", type=float, default=10.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--mount", default="portrait", help="portrait (legacy) | asym (per-run general/cupholder) | general | cupholder | tilted")
    ap.add_argument("--init-sd", type=float, default=15.0, help="initial yaw sigma, deg (PLAN: 20; first run used 15)")
    ap.add_argument("--traces", nargs="*", help="substring filters on 'drive/phone'")
    a = ap.parse_args()
    if a.raw: os.environ["COAST_RAW"] = a.raw
    if a.derived: os.environ["COAST_DERIVED"] = a.derived
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    TR = gsdc.list_traces()
    if a.traces:
        TR = [t for t in TR if any(f in f"{t[0]}/{t[1]}" for f in a.traces)]
    print(f"traces {len(TR)}  (parse/cache {time.time()-t0:.0f}s)  python {platform.python_version()} numpy {np.__version__} scipy {scipy.__version__}", flush=True)
    for drv, ph in TR:
        gsdc.load_span(drv, ph)
    kw = dict(every=a.every, mount=a.mount, init_sd=a.init_sd)
    jobs = [(d, p, s, kw) for d, p in TR for s in range(a.seeds)]
    t1 = time.time()
    if a.workers > 1:
        with Pool(a.workers) as pool:
            R = []
            for i, r in enumerate(pool.imap_unordered(job, jobs, chunksize=1)):
                R.append(r)
                if (i + 1) % 10 == 0: print(f"  {i+1}/{len(jobs)} jobs  {time.time()-t1:.0f}s", flush=True)
    else:
        R = [job(j) for j in jobs]
    wall = time.time() - t1
    R.sort(key=lambda r: (r["drv"], r["ph"], r["seed"]))
    errs = [r for r in R if "error" in r]
    cells = [r for r in R if "error" not in r]
    json.dump(dict(args=vars(a), wall=wall, results=R), open(out / "results.json", "w"))
    mc = {}
    for c in cells:
        k = c["mount"] if isinstance(c["mount"], str) else ("general" if tuple(c["mount"]) == synth.GENERAL_RPY else "cupholder" if a.mount in ("asym", "cupholder") else "other")
        mc[k] = mc.get(k, 0) + 1
    head = (f"mount {a.mount} {mc}  init_sd {a.init_sd}\n"
            f"traces {len(TR)}  seeds {a.seeds}  every {a.every}s  jobs {len(jobs)}  errors {len(errs)}  wall {wall:.0f}s  workers {a.workers}\n"
            f"python {platform.python_version()}  numpy {np.__version__}  scipy {scipy.__version__}  forks {sum(len(c['forks']) for c in cells)}")
    # per-trace table
    L = ["trace                              nForks/cell " + " ".join(f"T{T:>2d}" for T in (1, 10, 30, 60)) + "   NIS  max|yaw0| t_start"]
    for drv, ph in TR:
        cs = [c for c in cells if (c["drv"], c["ph"]) == (drv, ph)]
        if not cs: continue
        row = f"{drv+'/'+ph:34s} {int(np.median([len(c['forks']) for c in cs])):5d}      "
        for T in (1, 10, 30, 60):
            row += f" {inject.coverage([f for c in cs for f in c['forks']], T):.3f}"
        row += f"  {np.mean([c['nis'] for c in cs]):.2f}  {max(abs(c['yaw0']) for c in cs):5.1f}   {np.mean([c['ts'] for c in cs]):4.0f}"
        L.append(row)
    if errs:
        res = [(0, "all jobs completed without exception", "FAIL", f"{len(errs)} errors, e.g. {errs[0]}")]
        rep = head + "\n\n" + "\n".join(map(str, res))
        (out / "g0_report.txt").write_text(rep); print(rep); sys.exit(1)
    res, num = gate.evaluate(cells, init_sd=a.init_sd)
    rep = gate.format_report(res, num, head) + "\n\nper-trace pooled coverage (all seeds):\n" + "\n".join(L)
    (out / "g0_report.txt").write_text(rep + "\n")
    print(rep)


if __name__ == "__main__":
    main()
