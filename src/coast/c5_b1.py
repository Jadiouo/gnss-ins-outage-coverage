"""C5 stage 1 -- second-filter structure check "b1" and the HPH'/R_p diagnostic.  Design and pre-registration: research/phase3/stage5/C5_DESIGN.md.

b1 = the same 15-state EKF, the same frozen init_hybrid, the same simulator world, the same c2.run_filter -- with ONE difference: the Doppler velocity
update (the second update after every position update, c2.py:348) is skipped.  No existing module is edited: the filter class that c2.run_filter looks up
by its module-global name `EKF` is replaced for the duration of one call (context manager `patched_ekf`, same pattern as c2.transposed_alignment).

  * LogEKF(EKF)   -- behaves exactly like EKF (bitwise), additionally records rho = tr[(H P H')_EN] / tr[(R_p)_EN] before every executed position update.
  * velocity update is recognised by its design matrix (columns 3:6 non-zero); with vel_update=False it is a no-op (b1).
  * EKF.copy() builds a base-class EKF, so the outage forks inside run_filter are unaffected (they only propagate).

Known limitations (stated in C5_DESIGN.md s7):
  * b1 still starts from the Doppler-based velocity (init_hybrid and EKF initial v = Vm[ib]); only the later updates are removed.
  * rho is recorded for EXECUTED position updates only (a gated-out update never calls EKF.update; run_filter is not copied or edited).  n_rej is reported next to it.
"""
import time
from contextlib import contextmanager

import numpy as np

from . import c2
from .ekf import EKF

FILTERS = ("A", "b1")
SETTING = "cal"
RV = 1.0
BURN_S = 120.0                                    # c2.run_filter default burn-in (seconds after the init time); rho uses the same cut-off

# ----------------------------------------------------------------------------------------------- cells (frozen in C5_DESIGN.md s3)
B1_FAULTS = (("delay", 0.5), ("biasdrift", 1), ("biasdrift", 3), ("biasdrift", 6), ("biasdrift", 16), ("gap", 0.5), ("gap", 1.0), ("gap", 2.0), ("gap", 4.0),
             ("qscale", 0.3), ("rscale", 1.5), ("rscale", 4.0), ("lever", 8.0))
A_FAULTS = (("biasdrift", 6), ("biasdrift", 16), ("gap", 2.0), ("gap", 4.0))      # A's filter only for rho (Delta of A is taken from the frozen C2 result)


def lbl(cls, val):
    return c2.fault(cls, val)["label"]


def plan_formal():
    """[(fault dict, [filters])]: 14 b1 cells (base + 13 levels), of which base and 4 levels also run with A's filter (5 A cells)."""
    a = {lbl(c, v) for c, v in A_FAULTS}
    out = [(c2.fault(), ["A", "b1"])]
    for c, v in B1_FAULTS:
        out.append((c2.fault(c, v), ["A", "b1"] if lbl(c, v) in a else ["b1"]))
    return out


def plan_baseline():
    return [(c2.fault(), ["b1"])]


def plan_smoke():
    """One cell (the baseline), both filters."""
    return [(c2.fault(), ["A", "b1"])]


# ----------------------------------------------------------------------------------------------- the filters
class Recorder:
    def __init__(self):
        self.nprop, self.rho = [], []
        self.n_vel = 0
        self.n_vel_skipped = 0


def _is_velocity_update(H):
    return bool(np.any(H[:, 3:6] != 0))


class LogEKF(EKF):
    """Bitwise-identical to EKF; records rho before executed position updates, optionally drops the velocity update."""
    vel_update = True
    rec = None

    def __init__(s, *a, **k):
        super().__init__(*a, **k)
        s.nprop = 0

    def prop(s, f, w, dt_):
        s.nprop += 1
        super().prop(f, w, dt_)

    def update(s, z, H, Rm):
        if _is_velocity_update(H):
            if not s.vel_update:
                if s.rec is not None:
                    s.rec.n_vel_skipped += 1
                return
            if s.rec is not None:
                s.rec.n_vel += 1
        elif s.rec is not None:
            hph = H @ s.P @ H.T
            s.rec.nprop.append(s.nprop); s.rec.rho.append(float(np.trace(hph[:2, :2]) / np.trace(Rm[:2, :2])))
        super().update(z, H, Rm)


def make_ekf_class(vel_update, rec):
    return type("C5EKF", (LogEKF,), {"vel_update": bool(vel_update), "rec": rec})


@contextmanager
def patched_ekf(vel_update=True, rec=None):
    """Temporarily replace the filter class that c2.run_filter instantiates (module-global name EKF in coast.c2); restored on exit."""
    old = c2.EKF
    c2.EKF = make_ekf_class(vel_update, rec)
    try:
        yield
    finally:
        c2.EKF = old


def rho_summary(rec, fs=50.0, burn=BURN_S):
    """Median rho over executed position updates after the burn-in (same cut-off as the detector statistics: t >= t(init) + burn)."""
    if not rec.rho:
        return dict(rho_med=float("nan"), rho_n=0)
    n = np.asarray(rec.nprop); r = np.asarray(rec.rho)
    m = n >= int(round(burn * fs))
    return dict(rho_med=float(np.median(r[m])) if m.any() else float("nan"), rho_n=int(m.sum()))


def run_filter_c5(prep, filt, rv=RV, **kw):
    """c2.run_filter under filter variant `filt` ('A' = unchanged filter with logging, 'b1' = no velocity update).  Returns (run dict, extra dict for the cell record)."""
    assert filt in FILTERS, filt
    rec = Recorder(); t = time.perf_counter()
    with patched_ekf(vel_update=(filt == "A"), rec=rec):
        run = c2.run_filter(prep, rv, **kw)
    extra = dict(filt=filt, secs_filter=time.perf_counter() - t, n_vel=rec.n_vel, n_vel_skipped=rec.n_vel_skipped, **rho_summary(rec, prep["fs"], kw.get("burn", BURN_S)))
    return run, extra


# ----------------------------------------------------------------------------------------------- world runner
_T_OFF = {}


def drive_offset(drv, ph, *, pool, rcal, tend):
    """c2.choose_offset once per drive and process (it depends on the drive only: fault-free probe world, seed PROBE_SEED); identical to what c2.run_world computes per world."""
    k = (drv, tend)
    if k not in _T_OFF:
        _T_OFF[k] = c2.choose_offset(drv, ph, pool=pool, rcal=rcal, tend=tend)[0]
    return _T_OFF[k]


def run_world_c5(drv, ph, seed, plan, *, pool, rcal, tend=1500.0, truth=None, mount="asym", t_off=None, donor_rule="balanced", **kw):
    """All cells of one world.  plan = [(fault, [filters])].  Every cell is setting 'cal' (R = R_cal, innovation gate on).  The faulted data and the init are prepared once per fault
    and shared by the filter variants.  Cells carry: filt, rho_med, rho_n, n_vel, n_vel_skipped, secs_prepare, secs_filter."""
    if t_off is None:
        t_off = 0.0 if truth is not None else drive_offset(drv, ph, pool=pool, rcal=rcal, tend=tend)
    w = c2.make_world(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, mount=mount, truth=truth, noise="boot", t_off=t_off, donor_rule=donor_rule)
    out = []
    for flt, filts in plan:
        t = time.perf_counter(); prep = c2.prepare(w, flt); sp = time.perf_counter() - t
        if not prep["ok"]:
            out.append(dict(drive=drv, seed=seed, cls=flt["cls"], val=flt["val"], label=flt["label"], setting="all", filt="all", init=prep["init"], failed=True))
            continue
        for f in filts:
            run, extra = run_filter_c5(prep, f, RV, gate=True, forks=True, **kw)
            extra["secs_prepare"] = sp
            out.append(c2.cell_record(prep, SETTING, RV, run, extra))
    return out


# ----------------------------------------------------------------------------------------------- regression (M-B)
REG_REL_TOL = 1e-9                                 # nis_mean / nees / err relative tolerance across platforms (C2_DESIGN review round 2, M-B)
REG_COLS = [f"{p}{T}" for p in ("err", "nees") for T in c2.KEEP_T]


def _same(a, b):
    return bool(np.array_equal(np.asarray(a, float), np.asarray(b, float), equal_nan=True))


def _deq(a, b):
    """Exact equality of nested dicts / floats, nan == nan."""
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(_deq(a[k], b[k]) for k in a)
    try:
        return bool(a == b) or bool(np.isnan(a) and np.isnan(b))
    except TypeError:
        return False


def runs_identical(r1, r2):
    """Bitwise comparison of two c2.run_filter results (stats, windows, fork array)."""
    return (_deq(r1["stats"], r2["stats"]) and _deq(r1["stats_win"], r2["stats_win"]) and _same(r1["fork_arr"], r2["fork_arr"]) and len(r1["forks"]) == len(r2["forks"]))


def compare_to_stored(cell, ref, tol=REG_REL_TOL):
    """Cross-platform check of a freshly computed C2-equivalent baseline cell against the stored C2 record `ref` (dict: cov{T}, n_upd, n_rej, nis_mean, cols{name: list}).
    (a) coverage indicators of every T equal and n_upd, n_rej equal; (b) nis_mean and every fork err/nees column within relative `tol`.  Returns dict(pass, max_rel, problems)."""
    prob = []
    for T in c2.KEEP_T:
        a, b = cell["cov"][T], ref["cov"][str(T)]
        if not (a == b or (np.isnan(a) and np.isnan(b))):
            prob.append(f"cov{T}: {a} != {b}")
    for k in ("n_upd", "n_rej"):
        if cell["stats"][k] != ref[k]:
            prob.append(f"{k}: {cell['stats'][k]} != {ref[k]}")
    mr = 0.0

    def rel(x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        both = np.isfinite(x) & np.isfinite(y)
        if (np.isfinite(x) != np.isfinite(y)).any() or x.shape != y.shape:
            return float("inf")
        return float(np.max(np.abs(x[both] - y[both]) / np.maximum(np.abs(y[both]), 1e-300))) if both.any() else 0.0
    r = rel(cell["stats"]["nis_mean"], ref["nis_mean"]); mr = max(mr, r)
    if not r <= tol:
        prob.append(f"nis_mean rel {r:.2e}")
    ix = {c: i for i, c in enumerate(c2.FORK_COLS)}
    for name in REG_COLS:
        r = rel(cell["fork_arr"][:, ix[name]], ref["cols"][name]); mr = max(mr, r)
        if not r <= tol:
            prob.append(f"{name} rel {r:.2e}")
    return dict(passed=not prob, max_rel=mr, problems=prob)


def make_regress_ref(base_jsonl, forks_dir, drives, seed):
    """Reference for the regression from the frozen C2 outputs: for each drive the stored baseline 'cal' cell (t_off, cov, n_upd, n_rej, nis_mean) and the fork err/nees columns."""
    import json
    from pathlib import Path
    cells = {}
    with open(base_jsonl) as f:
        for ln in f:
            if ln.strip():
                c = json.loads(ln)
                if c["seed"] == seed and c["label"] == "base" and c["setting"] == "cal" and c["drive"] in drives:
                    cells[c["drive"]] = c
    ref = dict(seed=seed, source="runs/c2_formal_20261025/merged (results_base.jsonl + forks/)", drives={})
    for d in drives:
        c = cells[d]; z = np.load(Path(forks_dir) / f"{d}_s{seed}.npz"); cols = [str(x) for x in z["cols"]]; a = z[c["fork_key"]]
        ref["drives"][d] = dict(t_off=c["t_off"], cov=c["cov"], n_upd=c["stats"]["n_upd"], n_rej=c["stats"]["n_rej"], nis_mean=c["stats"]["nis_mean"],
                                cols={n: [None if not np.isfinite(v) else float(v) for v in a[:, cols.index(n)]] for n in REG_COLS})
    return ref


def regress_drive(drv, ph, seed, ref_d, *, pool, rcal, tend=1500.0, check_offset=True):
    """P1 regression for one drive: (1) same process, unpatched c2.run_filter vs patched A (vel_update=True, logging) must be bitwise identical; (2) vs the stored C2 cell within tolerance;
    (3) the chosen window offset equals the stored one.  Returns a dict of check results."""
    t_off = ref_d["t_off"]
    w = c2.make_world(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, noise="boot", t_off=t_off, donor_rule="balanced")
    prep = c2.prepare(w, c2.fault())
    r0 = c2.run_filter(prep, RV, gate=True, forks=True)
    r1, extra = run_filter_c5(prep, "A", RV, gate=True, forks=True)
    cell = c2.cell_record(prep, SETTING, RV, r1, extra)
    ref = dict(ref_d); ref["cols"] = {k: np.array([np.nan if v is None else v for v in x], float) for k, x in ref_d["cols"].items()}
    st = compare_to_stored(cell, ref)
    off_ok = (drive_offset(drv, ph, pool=pool, rcal=rcal, tend=tend) == t_off) if check_offset else True
    return dict(drive=drv, same_process_bitwise=runs_identical(r0, r1), stored_pass=st["passed"], stored_max_rel=st["max_rel"], stored_problems=st["problems"], offset_ok=off_ok,
                n_vel=extra["n_vel"], rho_med=extra["rho_med"])


def pool_from_arrays(arrays):
    """Noise pool dict date -> list of (n,2) series from {'<drive>__<phone>': e_span}.  Series are cast to float32 first -- exactly what the Kaggle bundle of the frozen C2 run stored -- so a local
    run and a kernel run (and the stored C2 outputs) see identical noise.  Same grouping and order as c2.load_noise_pool."""
    pool = {}
    for k in sorted(arrays):
        e = np.asarray(np.asarray(arrays[k], np.float32), float)
        pool.setdefault(k.split("__")[0][:10], []).append(e[np.isfinite(e).all(1)])
    return pool


def pool_digest(arrays):
    """Deterministic digest of the noise pool actually used by the kernel: sha256 over sorted keys and float32 bytes (the zip container itself is not deterministic)."""
    import hashlib
    h = hashlib.sha256()
    for k in sorted(arrays):
        h.update(k.encode()); h.update(np.ascontiguousarray(np.asarray(arrays[k], np.float32)).tobytes())
    return h.hexdigest()
