"""R2 -- simulator side of the second synthetic experiment (paper A revision).  Design (the specification; every function below cites its section):
research/phase3/stage6/R2_DESIGN.md.  Output format contract for the analysis side: research/phase3/stage6/R2_OUTPUT_SCHEMA.md.

Nothing in src/coast/c2.py (or any other file frozen by the C3 / C5 manifests) is edited.  This module imports the frozen constants and functions of `c2` and re-implements, as
copies, only the pieces that must differ (design s8.1, s8.2):
  * `streams()`            the ONE switch between the R2 random streams ("new") and run 1's streams ("old", for the regression only) -- s2.2
  * `make_world_r2`, `gap_starts_r2`, `impose_imu_r2` (+ biasdrift_late), `impose_gnss_r2` (+ shift), `prepare_r2`   copies of c2.make_world / gap_starts / impose_imu / impose_gnss / prepare
  * `run_filter_r2`        copy of c2.run_filter that also records every GNSS update (series) and adds t_abs / trP{T} to the fork array -- s2.4
  * `run_world_r2`, `plan_r2`, `plan_baseline_r2`, `plan_smoke_r2`
No monkeypatching of any `c2` name.  Every copy states its source function and line numbers (c2.py as frozen by the C5 manifest).  With mode="old" every copy reproduces the c2
original bit for bit (regression (A), tests/test_r2.py); mode="new" differs ONLY through `streams()`.
Pre-registered constants (design s9) are at the top of this file and travel with it into the freeze manifest.
"""
import hashlib
import time
import zlib

import numpy as np

from . import c2, initialize
from .ekf import EKF, Rz, resample
from .initialize import init_hybrid, yaw_error_deg
from .synth import FS_HI, resolve_mount, synth_imu, traj
from .wls import gm_noise

# ------------------------------------------------------------------------------------------------------------------ pre-registered constants (design s2.2, s2.3, s9, s12.2)
R2_TAG = 20261127
FAULT_SEEDS = tuple(range(3003, 3009))              # 17 drives x 6 = 102 fault worlds
CALIB_SEEDS = tuple(range(3009, 3025))              # baseline-only worlds: threshold calibration group
VALID_SEEDS = tuple(range(3025, 3041))              # baseline-only worlds: false-alarm validation group
BASELINE_SEEDS = CALIB_SEEDS + VALID_SEEDS
SMOKE_SEED = 5001
REGISTERED_SEEDS = FAULT_SEEDS + BASELINE_SEEDS
R_SETTINGS_R2 = {"cal": 1.0, "cons": 4.0, "rfix": 0.55}          # variance multipliers (position and velocity alike); "rstar" is tuned per run
BIAS_ONSET_LATE = 800.0                              # s after trace start: onset of "biasdrift_late" (ramp BIAS_RAMP = 60 s as for biasdrift)
LATE_CLS = "biasdrift_late"
LATE_K = (6, 16)
TINY_DELAY = 0.001                                   # X3: the 1 ms perturbation cell
Q_LOW_LEVELS = (0.1, 0.3)                            # gain cons and rstar cells (s2.3)
RFIX_FAULTS = (("biasdrift", 6), ("biasdrift", 16), ("gap", 2.0), ("gap", 4.0), ("qscale", 0.1), ("qscale", 0.3), ("delay", 0.5))     # base + these 7 levels get an rfix cell
NOFORK_LABELS = ("delay:0.001",)                     # cells without outage forks
STREAM_MODES = ("new", "old")
COMP_IMU, COMP_HORIZ, COMP_VERT, COMP_VEL, COMP_GAP, COMP_BIAS, COMP_COLOR = 1, 2, 3, 4, 5, 6, 7
OLD_KEYS = {COMP_GAP: 7003, COMP_BIAS: 7002, COMP_COLOR: 7004}   # run 1: default_rng([seed, key]); COMP_HORIZ/VERT/VEL shared default_rng([seed, 7001]); COMP_IMU = default_rng(seed)
MAX_COMP = 7

# per-update series (s2.4): scalar columns besides t (float64), ci (int32), status (int8); order of the (n, 32) float32 matrix
SERIES_COLS = ("nis_pos", "nis_vel", "nu_E", "nu_N", "nu_U", "S_EE", "S_NN", "S_EN", "S_UU", "nuv_E", "nuv_N", "Sv_EE", "Sv_NN", "Sv_EN",
               "rpos_E", "rpos_N", "rpos_U", "rvel_E", "rvel_N", "ep_E", "ep_N", "shift_E", "shift_N", "vf_E", "vf_N",
               "ba_x", "ba_y", "ba_z", "bg_x", "bg_y", "bg_z", "chib")
FORK_COLS_R2 = tuple(c2.FORK_COLS) + ("t_abs",) + tuple(f"trP{T}" for T in c2.KEEP_T)       # 32 + 1 + 8 = 41 columns (s2.4 b)
PLAN_CELLS_FAULT = 100                               # 85 (run 1) + 15 (s2.3)
PLAN_CELLS_BASELINE = 6                              # 5 R settings of run 1 + rfix


# ------------------------------------------------------------------------------------------------------------------ random streams (design s2.2)
def seed_sequence(drive, seed, comp):
    """SeedSequence([R2_TAG, seed, crc32(drive), comp]) (s2.2)."""
    return np.random.SeedSequence([R2_TAG, int(seed), zlib.crc32(drive.encode()), int(comp)])


def new_rng(drive, seed, comp):
    """rng(drive, seed, comp) = default_rng(SeedSequence([R2_TAG, seed, crc32(drive), comp])) (s2.2); a fresh Generator on every call."""
    return np.random.default_rng(seed_sequence(drive, seed, comp))


class Streams:
    """Random-number sources of one world.  `imu_seed()` is what synth_imu takes as its seed; `rng(comp)` is the Generator of component comp (1..7)."""
    def __init__(self, mode, rng, imu_seed):
        self.mode, self.rng, self.imu_seed = mode, rng, imu_seed


def streams(mode, drive, seed):
    """THE single switch between the random-stream definitions (design s2.2, s8.1).  Every other function of this module obtains its randomness only through the returned object.
    mode="new": component comp of world (drive, seed) = new_rng(drive, seed, comp), rebuilt on every call (so all fault levels of a world share one stream per component);
                IMU noise: the SeedSequence object itself is passed to synth_imu (default_rng accepts it; synth.py untouched).
    mode="old": run 1's construction (regression only): IMU seed = the integer seed; components 2, 3, 4 (horizontal bootstrap, vertical, velocity noise) return the SAME
                Generator object default_rng([seed, 7001]) (they are drawn from it one after the other, in this order); components 5, 6, 7 (gap, bias phase, colored R) are
                default_rng([seed, 7003 | 7002 | 7004]) rebuilt on every call (c2.py:209, 224, 247); component 1 as a Generator is default_rng(seed) (what synth_imu does with the integer)."""
    drive = str(drive); seed = int(seed)
    if mode == "new":
        def rng(comp):
            return new_rng(drive, seed, comp)

        def imu_seed():
            return seed_sequence(drive, seed, COMP_IMU)
    elif mode == "old":
        shared = np.random.default_rng([seed, 7001])

        def rng(comp):
            if comp in (COMP_HORIZ, COMP_VERT, COMP_VEL):
                return shared
            if comp == COMP_IMU:
                return np.random.default_rng(seed)
            return np.random.default_rng([seed, OLD_KEYS[comp]])

        def imu_seed():
            return seed
    else:
        raise ValueError(f"unknown stream mode {mode!r}")
    return Streams(mode, rng, imu_seed)


# ------------------------------------------------------------------------------------------------------------------ world (copy of c2.make_world, c2.py:173-205)
def make_world_r2(drv, ph, seed, *, pool, rcal, tend=1500.0, mount="asym", truth=None, raw=None, derived=None, t_off=0.0, mode="new"):
    """Design s2.2.  Copy of c2.make_world (c2.py:173-205) restricted to noise="boot", donor_rule="balanced" (the only formal setting); the donor date is the balanced rule
    (crc32(drive) + seed) mod n_dates (c2.py:191; a design balance, not a random draw).  All randomness comes from `streams(mode, drv, seed)`; with mode="old" the result equals
    c2.make_world bit for bit."""
    w = c2.World(); w.drv, w.ph, w.seed, w.t_off = drv, ph, seed, t_off
    tr = dict(truth) if truth is not None else c2.load_truth_span(drv, ph, tend, raw=raw, derived=derived, t_off=t_off)
    if truth is not None and tend:
        tr["t1"] = min(tr["t1"], tr["t0"] + tend)
    w.tr = tr
    st = streams(mode, drv, seed); w.st = st; w.mode = mode
    w.mount = resolve_mount(mount, f"{drv}/{ph}/{seed}")                                                           # c2.py:183 (key contains the drive)
    w.A0, w.G0, w.tru = synth_imu(tr, st.imu_seed(), 1.0, 9.79, False, w.mount, ba0sd=c2.WORLD_BA0SD, bg0sd=c2.WORLD_BG0SD)   # c2.py:184; component 1
    t_lo = tr["t0"] + 10; t_hi = tr["t1"] - 1
    w.Tc = np.arange(np.ceil(t_lo), np.floor(t_hi), 1.0); n = len(w.Tc)
    pc, vc, _ = traj(tr, w.Tc); w.pc, w.vc = pc, vc
    w.th_c = w.tru["th"][np.clip(np.round((w.Tc - w.tru["t"][0]) * FS_HI).astype(int), 0, len(w.tru["th"]) - 1)]
    dates = sorted(d for d in pool if d != drv[:10]) or sorted(pool)
    w.donor = dates[(zlib.crc32(drv.encode()) + seed) % len(dates)]
    w.noise = "boot"
    w.boot = c2.block_bootstrap(st.rng(COMP_HORIZ), n, pool[w.donor])                                              # component 2
    w.zn = st.rng(COMP_VERT).standard_normal(n) * c2.SIG_PZ                                                        # component 3
    w.vn = c2.vel_noise(st.rng(COMP_VEL), n, np.sqrt(rcal["vel"]))                                                  # component 4
    w.rcal = rcal
    w.rng_fault_seed = seed
    return w


# ------------------------------------------------------------------------------------------------------------------ fault injection (copies of c2.py:207-258)
def gap_starts_r2(w, v):
    """Design s2.2 (component 5).  Copy of c2.gap_starts (c2.py:207-215): absolute start times of the unflagged IMU gaps of length v."""
    rng = w.st.rng(COMP_GAP); s = w.tr["t0"] + c2.GAP_FIRST; gaps = []
    while True:
        s += rng.exponential(c2.GAP_MEAN_INTERVAL)
        if s > w.tr["t1"]:
            break
        gaps.append(s); s += v
    return gaps


def bias_onset(cls):
    """Onset (s after trace start) of the sinusoidal bias drift of fault class cls: 300 s for biasdrift (c2.BIAS_ONSET), 800 s for biasdrift_late (design s2.3)."""
    return BIAS_ONSET_LATE if cls == LATE_CLS else c2.BIAS_ONSET


def impose_imu_r2(w, flt):
    """Design s2.2, s2.3.  Copy of c2.impose_imu (c2.py:218-238) plus the class biasdrift_late: same amplitudes (c2.bias_amplitudes(k)), same phases (component 6), same
    period, onset t_on = BIAS_ONSET_LATE (800 s) after the trace start with the 60 s ramp: on = clip((t - 800) / 60, 0, 1) (design s2.3).  The drift is not applied before t_on."""
    A = w.A0.copy(); G = w.G0.copy(); c, v = flt["cls"], flt["val"]
    if c == "delay":
        A[:, 0] += v * 1e3; G[:, 0] += v * 1e3
    elif c in ("biasdrift", LATE_CLS):
        aa, ag = c2.bias_amplitudes(float(v)); rng = w.st.rng(COMP_BIAS); t = A[:, 0] / 1e3 - w.tr["t0"]
        ph_a = rng.uniform(0, 2 * np.pi, 3); ph_g = rng.uniform(0, 2 * np.pi, 3)
        on = np.clip((t - bias_onset(c)) / c2.BIAS_RAMP, 0.0, 1.0)[:, None]
        A[:, 1:4] += on * aa * np.sin(2 * np.pi * t[:, None] / c2.BIAS_PERIOD_A + ph_a)
        G[:, 1:4] += on * ag * np.sin(2 * np.pi * t[:, None] / c2.BIAS_PERIOD_G + ph_g)
    elif c == "gap":
        gaps = gap_starts_r2(w, v)

        def drop(X):
            t = X[:, 0] / 1e3; keep = np.ones(len(X), bool)
            for g0 in gaps:
                keep &= ~((t >= g0) & (t < g0 + v))
            return X[keep]
        A = drop(A); G = drop(G)
    return A, G


def impose_gnss_r2(w, flt):
    """Design s2.2, s2.4.  Copy of c2.impose_gnss (c2.py:241-257), additionally returning `shift` (n, 2): the deterministic displacement of the measured position relative to the
    truth (lever arm: the rotated vector; offset: the constant; zeros otherwise).  Returns (Pc (n,3), Vm (n,2), shift (n,2)); Pc and Vm equal c2.impose_gnss bit for bit in mode "old"."""
    c, v = flt["cls"], flt["val"]
    s = float(v) if c == "rscale" else 1.0
    noise = w.boot * s
    if c == "colorR":
        rng = w.st.rng(COMP_COLOR); sd = w.boot.std(0)
        g = gm_noise(len(w.Tc), 1.0, float(v), rng, dim=2) * sd
        noise = np.sqrt(1 - c2.COLOR_W) * noise + np.sqrt(c2.COLOR_W) * g
    Pc = w.pc.copy(); Pc[:, :2] += noise; Pc[:, 2] += w.zn * s
    shift = np.zeros((len(w.Tc), 2))
    if c == "lever":
        lx, ly = c2.LEVER_DIR[0] * v, c2.LEVER_DIR[1] * v; cs, sn = np.cos(w.th_c), np.sin(w.th_c)
        shift[:, 0] = cs * lx - sn * ly; shift[:, 1] = sn * lx + cs * ly
        Pc[:, 0] += cs * lx - sn * ly; Pc[:, 1] += sn * lx + cs * ly
    elif c == "offset":
        shift[:, 0] = c2.OFFSET_DIR[0] * v; shift[:, 1] = c2.OFFSET_DIR[1] * v
        Pc[:, 0] += c2.OFFSET_DIR[0] * v; Pc[:, 1] += c2.OFFSET_DIR[1] * v
    Vm = w.vc[:, :2] + w.vn * s
    return Pc, Vm, shift


# ------------------------------------------------------------------------------------------------------------------ prepare (copy of c2.prepare, c2.py:275-296)
def prepare_r2(w, flt, fs=50.0):
    """Faulted data + frozen hybrid initialisation.  Copy of c2.prepare (c2.py:275-296) using the R2 injectors; additionally stores `shift`.  Same Prep dict as c2.prepare."""
    A, G = impose_imu_r2(w, flt); Pc, Vm, shift = impose_gnss_r2(w, flt)
    tt, Ai, Gi = resample(A, G, fs)
    with c2.transposed_alignment(flt["cls"] == "transpose"):
        r = init_hybrid(tt, Ai, Gi, w.Tc, Vm, fs)
    gaps = [(g, g + float(flt["val"])) for g in gap_starts_r2(w, flt["val"])] if flt["cls"] == "gap" else []
    prep = dict(w=w, flt=flt, gaps=gaps, tt=tt, Ai=Ai, Gi=Gi, Pc=Pc, Vm=Vm, fs=fs, init={k: v for k, v in r.items() if k != "R_est"}, ok="failed" not in r, shift=shift)
    if not prep["ok"]:
        return prep
    kb = int(np.argmin(np.abs(tt - (tt[0] + r["t_start"])))); ib = int(np.searchsorted(w.Tc, tt[kb], side="right") - 1)
    Rb = r["R_est"]
    if flt["cls"] == "yaw90":
        Rb = Rz(np.radians(90.0)) @ Rb
    wn = int(initialize.HYBRID_STATIC_WIN * fs)
    bg0 = Gi[r["ks"] - wn:r["ks"]].mean(0) if r["branch"] == "static" else np.zeros(3)
    it0 = int(np.argmin(np.abs(w.tru["t"] - tt[kb])))
    yaw0 = yaw_error_deg(Rz(w.tru["th"][it0]) @ w.tru["Rm"], Rb)
    prep.update(kb=kb, ib=ib, Rb=Rb, bg0=bg0)
    prep["init"]["yaw_err0"] = float(yaw0)
    return prep


# ------------------------------------------------------------------------------------------------------------------ filter with per-update series (copy of c2.run_filter, c2.py:317-372)
class SeriesSelfCheckError(RuntimeError):
    """Design s5.8 item 1: the series disagrees with the run's own statistics."""


def fork_array_r2(forks):
    """(nfork, 41) float array: c2.fork_array columns (FORK_COLS, unchanged) + t_abs + trP{T} (design s2.4 b)."""
    base = c2.fork_array(forks)
    ex = np.full((len(forks), 1 + len(c2.KEEP_T)), np.nan)
    for i, f in enumerate(forks):
        ex[i, 0] = f["t_abs"]
        for j, T in enumerate(c2.KEEP_T):
            if T in f["trP"]:
                ex[i, 1 + j] = f["trP"][T]
    return np.hstack([base, ex])


def run_filter_r2(prep, rv=1.0, *, gate=True, forks=True, series=True, keep64=False, init_sd=20.0, burn=120.0, tstart=150.0, every=60.0, T_out=60, p0_bg=np.radians(0.5), p0_ba=0.1):
    """Design s2.4 (a), (b), s5.8 item 1.  Copy of c2.run_filter (c2.py:317-372): identical filter arithmetic and order of operations, so `stats`, `stats_win` and the original 32 columns of
    `fork_arr` equal c2.run_filter's bit for bit (series on or off).  Additions (read-only on the filter state): (1) with series=True every GNSS update (also gated-out and force-accepted
    ones) is recorded -- see SERIES_COLS and R2_OUTPUT_SCHEMA.md s5; (2) the fork array gets t_abs (= filter time of the fork) and trP{T} (east-north trace of the position covariance after
    T s of outage); (3) for the class biasdrift_late the bias window starts at max(t_stat0, t0 + 800 + 60 s) and in_eff uses it.
    Returns dict(stats, stats_win, forks, fork_arr, series (None or dict(t, ci, s, x)), rho (dict(init, bias): median over the accepted updates of each statistics window of tr(H P H')_EN / tr(R_p)_EN, R_p already multiplied by rv), trRp_EN (float: Rp[0,0] + Rp[1,1] actually used, the denominator of rho), nis64 (None or (n, 2) float64: position and velocity NIS before the float32 cast), x64 (the full float64 series matrix, only with keep64=True; for tests), t_stat0, t_eff0, n_epoch).  Raises SeriesSelfCheckError if the series mean NIS differs
    from stats_win (design s5.8 item 1, tolerance 0)."""
    w, flt = prep["w"], prep["flt"]; fs = prep["fs"]; tt, Ai, Gi = prep["tt"], prep["Ai"], prep["Gi"]
    Pc, Vm, Tc, kb, ib = prep["Pc"], prep["Vm"], w.Tc, prep["kb"], prep["ib"]; shift = prep["shift"]; pc = w.pc
    qf = float(flt["val"]) if flt["cls"] == "qscale" else 1.0
    qa0, qg0, qba0, qbg0 = 3e-2 * qf, 1.5e-3 * qf, 2e-3 * qf, 2e-5 * qf
    P0 = np.zeros((15, 15)); P0[0:3, 0:3] = np.eye(3) * 100; P0[3:6, 3:6] = np.eye(3) * 1.0
    P0[6:8, 6:8] = np.eye(2) * np.radians(2) ** 2; P0[8, 8] = np.radians(init_sd) ** 2
    P0[9:12, 9:12] = np.eye(3) * p0_ba ** 2; P0[12:15, 12:15] = np.eye(3) * p0_bg ** 2
    f = EKF(prep["Rb"], Pc[ib].copy() * [1, 1, 0], np.r_[Vm[ib], 0.0], qa0, qg0, qba0, qbg0, P0); f.bg = prep["bg0"].copy()
    Hp = np.zeros((3, 15)); Hp[:, 0:3] = np.eye(3); Hv = np.zeros((2, 15)); Hv[:, 3:5] = np.eye(2)
    Rp = np.diag(w.rcal["pos"]) * rv; Rv = np.diag(w.rcal["vel"]) * rv
    tru = w.tru; tr = w.tr
    ci = ib + 1; recs = []; nis_l = []; al_l = []; sp_l = []; nrej = 0; nrej_tot = 0; nupd = 0
    t_stat0 = tt[kb] + burn; t_eff0 = max(t_stat0, tr["t0"] + bias_onset(flt["cls"]) + c2.BIAS_RAMP); gaps = prep.get("gaps", []); t_l = []
    eff_cls = flt["cls"] in ("biasdrift", LATE_CLS)
    rows = []; ts = []; cis = []; sts = []; rho_t = []; rho_v = []; rho_den = float(Rp[0, 0] + Rp[1, 1])
    nan2 = np.full(3, np.nan)
    next_fork = max(tt[0] + tstart, tt[kb] + burn)
    for k in range(kb + 1, len(tt)):
        f.prop(Ai[k], Gi[k], 1 / fs); t = tt[k]
        while ci < len(Tc) and Tc[ci] <= t:
            z = Pc[ci] - f.p; S = Hp @ f.P @ Hp.T + Rp; S2 = S[:2, :2]; nis = float(z[:2] @ np.linalg.solve(S2, z[:2]))
            ok = (nis <= c2.GATE_NIS) or (not gate)
            if series:                                                          # read-only snapshot of the state before the update
                ep = f.p[:2] - pc[ci, :2]; vf = f.v[:2].copy(); ba = f.ba.copy(); bg = f.bg.copy()
                chib = float(f.ba @ np.linalg.solve(f.P[9:12, 9:12], f.ba) + f.bg @ np.linalg.solve(f.P[12:15, 12:15], f.bg))
            if ok or nrej >= c2.MAXREJ:
                if ok and t >= t_stat0:
                    spd = float(np.hypot(f.v[0], f.v[1])); nis_l.append(nis); sp_l.append(spd); t_l.append(t)
                    rho_t.append(t); rho_v.append(float(f.P[0, 0] + f.P[1, 1]) / rho_den)      # rho = tr(H P H')_EN / tr(R_p)_EN before this update (c5_b1.LogEKF's definition), same accepted set as the NIS statistics
                    if spd > 2.0:
                        u = f.v[:2] / spd; al_l.append(float(u @ z[:2] / np.sqrt(u @ S2 @ u)))
                    else:
                        al_l.append(np.nan)
                f.update(z, Hp, Rp); nrej = 0; nupd += 1; status = 1 if ok else 2
            else:
                nrej += 1; nrej_tot += 1; status = 0
            zv = Vm[ci] - f.v[:2]                                               # the same array c2.run_filter passes to the velocity update (c2.py:348)
            if series:
                Sv = Hv @ f.P @ Hv.T + Rv; nis_vel = float(zv @ np.linalg.solve(Sv, zv))
            f.update(zv, Hv, Rv)
            if series:
                rpos = (Pc[ci] - f.p) if status else nan2; rvel = Vm[ci] - f.v[:2]
                rows.append((nis, nis_vel, z[0], z[1], z[2], S[0, 0], S[1, 1], S[0, 1], S[2, 2], zv[0], zv[1], Sv[0, 0], Sv[1, 1], Sv[0, 1],
                             rpos[0], rpos[1], rpos[2], rvel[0], rvel[1], ep[0], ep[1], shift[ci, 0], shift[ci, 1], vf[0], vf[1],
                             ba[0], ba[1], ba[2], bg[0], bg[1], bg[2], chib))
                ts.append(float(t)); cis.append(ci); sts.append(status)
            ci += 1
        if forks and t >= next_fork and t + T_out < tt[-1] - 1:
            next_fork = t + every
            pk_, vk, _ = traj(tr, np.array([t]))
            if np.hypot(*vk[0, :2]) < 3:
                continue
            g = f.copy(); n = int(T_out * fs); rec = {}; trp = {}
            i_ = int(np.argmin(np.abs(tru["t"] - t))); yaw_e = yaw_error_deg(Rz(tru["th"][i_]) @ tru["Rm"], f.R)
            e0 = float(np.linalg.norm(pk_[0, :2] - f.p[:2]))
            tn = t + np.arange(1, n + 1) / fs; pn, _, _ = traj(tr, tn)
            for j in range(1, n + 1):
                g.prop(Ai[k + j], Gi[k + j], 1 / fs)
                if j % 50 == 0:
                    et = pn[j - 1, :2] - g.p[:2]; T = j // 50
                    if T in c2.KEEP_T:
                        rec[T] = (float(np.linalg.norm(et)), float(et @ np.linalg.solve(g.P[0:2, 0:2], et)))
                        trp[T] = float(g.P[0, 0] + g.P[1, 1])
            ends = [ge for gs, ge in gaps if gs <= t]
            dgap = float(t - min(max(ends), t)) if ends else float("nan")
            recs.append(dict(t=float(t - tt[0]), e0=e0, yaw_err=yaw_e, spd=float(np.hypot(*vk[0, :2])), dgap=dgap, in_eff=float(t >= (t_eff0 if eff_cls else t_stat0)),
                             nrej_cum=int(nrej_tot), nupd_cum=int(nupd), rec=rec, trP=trp, t_abs=float(t)))
    t_a = np.array(t_l); nis_a = np.array(nis_l); al_a = np.array(al_l); sp_a = np.array(sp_l)
    st = c2.stat_block(t_a, nis_a, al_a, sp_a, -np.inf); st["n_rej"] = int(nrej_tot)
    sw = {"init": st, "bias": c2.stat_block(t_a, nis_a, al_a, sp_a, t_eff0)}
    rho_t = np.array(rho_t); rho_v = np.array(rho_v)
    rho = dict(init=float(np.median(rho_v)) if len(rho_v) else float("nan"), bias=float(np.median(rho_v[rho_t >= t_eff0])) if (rho_t >= t_eff0).any() else float("nan"))
    ser = None; nis64 = None; x64 = None
    if series:
        x64 = np.array(rows, float).reshape(len(rows), len(SERIES_COLS)); nis64 = x64[:, :2].copy()
        ser = dict(t=np.array(ts, float), ci=np.array(cis, np.int32), s=np.array(sts, np.int8), x=x64.astype(np.float32))
        _self_check(nis64[:, 0], ser["t"], ser["s"], t_stat0, t_eff0, sw)
    return dict(stats=st, stats_win=sw, forks=recs, fork_arr=fork_array_r2(recs), series=ser, nis64=nis64, x64=x64 if keep64 else None, rho=rho, trRp_EN=rho_den, t_stat0=float(t_stat0), t_eff0=float(t_eff0), n_epoch=len(ts))


def _self_check(nis64, t, s, t_stat0, t_eff0, sw):
    """Design s5.8 item 1: recompute the window means of the position NIS from the series (float64) and compare with stats_win, tolerance 0 (nan == nan)."""
    for name, t0 in (("init", t_stat0), ("bias", t_eff0)):
        m = (s == 1) & (t >= t0); a = nis64[m]
        mean = float(a.mean()) if len(a) else float("nan"); ref = sw[name]["nis_mean"]
        if int(m.sum()) != sw[name]["n_upd"] or not (mean == ref or (np.isnan(mean) and np.isnan(ref))):
            raise SeriesSelfCheckError(f"series mean NIS ({name}) {mean!r} / n {int(m.sum())} != stats_win {ref!r} / n {sw[name]['n_upd']}")


# ------------------------------------------------------------------------------------------------------------------ plan (design s2.3)
def plan_r2():
    """Design s2.3.  The fault-world plan = c2_run.plan_formal (85 cells, scripts/c2_run.py:28-44, replicated here because scripts/ is not importable from src/) plus 15 cells:
    qscale 0.1 / 0.3 gain cons and rstar (4); base and the 7 levels of RFIX_FAULTS gain rfix (8); delay:0.001 at cal without forks (1); biasdrift_late k = 6, 16 at cal (2).
    Returns [(fault dict, [settings])] (100 cells).  Appended settings come last in each entry; new faults come last."""
    plan = [(c2.fault(), ["cal", "cons", "rstar", "cal_ng", "rstar_ng", "rfix"])]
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
            if cls == "qscale" and v in Q_LOW_LEVELS:
                st += ["cons", "rstar"]
            if (cls, v) in RFIX_FAULTS:
                st.append("rfix")
            plan.append((c2.fault(cls, v), st))
    plan.append((c2.fault("delay", TINY_DELAY), ["cal"]))
    for k in LATE_K:
        plan.append((c2.fault(LATE_CLS, k), ["cal"]))
    return plan


def plan_baseline_r2():
    """Design s2.3: the only-baseline worlds run 6 cells: base at cal, cons, rstar, cal_ng, rstar_ng (as run 1) and rfix."""
    return [(c2.fault(), ["cal", "cons", "rstar", "cal_ng", "rstar_ng", "rfix"])]


def plan_smoke_r2():
    """Design s9 step 3: smoke test = baseline cal plus two fault cells (one IMU-side with forks, one biasdrift_late)."""
    return [(c2.fault(), ["cal"]), (c2.fault("gap", 4.0), ["cal"]), (c2.fault(LATE_CLS, 16), ["cal"])]


# ------------------------------------------------------------------------------------------------------------------ one world
def cell_label_key(label, setting):
    return f"{label}@{setting}"


def run_world_r2(drv, ph, seed, plan, *, pool, rcal, tend=1500.0, mount="asym", truth=None, raw=None, derived=None, t_off=0.0, mode="new", series=True, nofork_labels=NOFORK_LABELS, **kw):
    """Design s2.2-s2.4, s5.8, s8.1.  All cells of one world.  Copy of c2.run_world (c2.py:440-466) with: R2 world / injectors / filter; settings cal, cons, rfix from R_SETTINGS_R2 and rstar
    tuned with c2.tune_rstar (the final run, not the tuning runs, is the one recorded); `t_off` is passed in (fixed, never probed); cells whose label is in `nofork_labels` (default NOFORK_LABELS) run without forks (the regression passes () to compare them with c2).
    Returns dict(cells=[record dicts], forks={'<label>@<setting>': (nfork, 41) array}, series={'<label>@<setting>': dict(t, ci, s, x)}, secs={'<label>@<setting>': filter seconds},
    secs_prepare={label: seconds}).  The records contain run 1's `c2.cell_record` fields plus world, phone, fork_key, series_key, n_epoch, n_epoch_acc, t_stat0, t_eff0, t_tr0;
    `mode`, `fork_file`, `series_file` are added by the runner."""
    w = make_world_r2(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, mount=mount, truth=truth, raw=raw, derived=derived, t_off=t_off, mode=mode)
    out = dict(cells=[], forks={}, series={}, secs={}, secs_prepare={})
    for flt, settings in plan:
        t = time.perf_counter(); prep = prepare_r2(w, flt); out["secs_prepare"][flt["label"]] = time.perf_counter() - t
        if not prep["ok"]:
            out["cells"].append(dict(drive=drv, seed=seed, cls=flt["cls"], val=flt["val"], label=flt["label"], setting="all", init=prep["init"], failed=True, world=f"{drv}_s{seed}", phone=ph))
            continue
        nofork = flt["label"] in nofork_labels
        for s in settings:
            t = time.perf_counter()
            sb, gate = c2.parse_setting(s); extra = {}
            if sb == "rstar":
                cache = {}

                def ev(rv):
                    cache[rv] = run_filter_r2(prep, rv, gate=gate, forks=False, series=False, **kw)
                    return cache[rv]["stats"]["nis_mean"]
                rv, m, conv, nev = c2.tune_rstar(ev)
                run = run_filter_r2(prep, rv, gate=gate, forks=not nofork, series=series, **kw) if np.isfinite(m) else run_filter_r2(prep, rv, gate=gate, forks=False, series=series, **kw)
                extra.update(rstar_conv=bool(conv), rstar_nev=nev, rstar_nis_tuned=m)
            else:
                rv = R_SETTINGS_R2[sb]
                run = run_filter_r2(prep, rv, gate=gate, forks=not nofork, series=series, **kw)
            key = cell_label_key(flt["label"], s)
            extra.update(rho=run["rho"], trRp_EN=run["trRp_EN"], world=f"{drv}_s{seed}", phone=ph, n_epoch=int(run["n_epoch"]), t_stat0=run["t_stat0"], t_eff0=run["t_eff0"], t_tr0=float(w.tr["t0"]))
            if run["series"] is not None:
                extra.update(series_key=key, n_epoch_acc=int((run["series"]["s"] > 0).sum()))
                out["series"][key] = run["series"]
            rec = c2.cell_record(prep, s, rv, run, extra)
            fa = rec.pop("fork_arr")
            if not nofork:
                out["forks"][key] = fa; rec["fork_key"] = key
            out["cells"].append(rec)
            out["secs"][key] = time.perf_counter() - t
    return out


# ------------------------------------------------------------------------------------------------------------------ content digests (design s8.4 item 8, s10; C5_DESIGN s9 S5)
def content_digest_arrays(arrays):
    """sha256 over the sorted keys of a dict of arrays: key (utf-8), 0, dtype.str, 0, str(shape), 0, C-contiguous bytes.  Independent of any zip container / timestamp."""
    h = hashlib.sha256()
    for k in sorted(arrays):
        a = np.ascontiguousarray(arrays[k])
        h.update(k.encode()); h.update(b"\0"); h.update(a.dtype.str.encode()); h.update(b"\0"); h.update(str(a.shape).encode()); h.update(b"\0"); h.update(a.tobytes())
    return h.hexdigest()


def content_digest_npz(path):
    """Content digest of an npz file (see content_digest_arrays)."""
    with np.load(path) as z:
        return content_digest_arrays({k: z[k] for k in z.files})


def content_digest_bytes(path):
    """Content digest of a text file (the jsonl carries no timestamps): sha256 of its bytes."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()
