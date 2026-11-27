"""C2 fault-injection study (PLAN s3) -- simulator.  Design and pre-registration: research/phase3/stage4/C2_DESIGN.md.

Differences from inject.run_trace (which stays untouched, it is the G0 gate):
  * TRUTH noise and FILTER model are separate.  Truth GNSS position noise = block bootstrap of dev-set WLS-SPAN residuals (heavy tails,
    day-scale variation, ~1.7 s correlation); truth GNSS velocity noise = Gauss-Markov with a heavy-tail scale mixture.  The filter uses the
    nominal Q and a white diagonal R taken from R_table.csv (dev2020, ALL, WLS-SPAN / DOP-GT1Hz) times an R-setting multiplier `rv`.
  * Initialisation = the FROZEN init_hybrid (Doppler-like velocity = the filter's own velocity measurement), no d_imu compensation.
  * Faults are injected at the IMU stream, the GNSS measurements or the alignment (see FAULT_GRID); all cells of one world (drive, seed) share
    the same IMU/GNSS noise draws, so fault-minus-baseline differences are paired.
  * The filter has a standard innovation gate (position NIS > GATE_NIS => position update skipped; forced re-acceptance after MAXREJ in a row),
    needed because the residual pool contains WLS glitches of 100+ m.
  * Per-run detector statistics (NIS mean, along-track innovation mean, corr(NIS, speed)) are collected over accepted post-burn-in updates.
"""
import csv
import glob
import os
import zlib
from contextlib import contextmanager

import numpy as np
from scipy.stats import chi2

from . import initialize
from .ekf import EKF, Rz, enu, resample
from .gsdc import load_span
from .initialize import gravity_align, init_hybrid, yaw_error_deg
from .synth import FS_HI, resolve_mount, synth_imu, traj, truth_from_arrays
from .wls import gm_noise

C95 = chi2.ppf(0.95, 2)
GATE_NIS = float(chi2.ppf(1 - 1e-4, 2))     # 18.42
MAXREJ = 5
KEEP_T = (1, 2, 5, 10, 20, 30, 45, 60)
SIG_PZ = 8.0                                 # vertical: white, same in truth and filter (never enters the horizontal metrics)
BLOCK_S = 30.0                               # bootstrap block length
VEL_TAU = 1.1                                # s, DOP-GT1Hz velocity-error correlation time (R_table)
TAIL_P, TAIL_MULT = 0.05, 2.5                # velocity heavy tail: 5 % of 30 s blocks have 2.5x scale
WORLD_BA0SD, WORLD_BG0SD = 0.05, 5e-4          # true turn-on biases (m/s^2, rad/s): Pixel-like (measured median |gyro mean| 4e-4 rad/s); G0 used 3e-3 with a static window
COLOR_W = 0.5                                # colored-R fault: fraction of noise VARIANCE that is replaced by a long-tau GM term
LEVER_DIR = (0.8, 0.6)                       # vehicle frame (fwd, left), unit vector
OFFSET_DIR = (np.sqrt(0.5), np.sqrt(0.5))    # ENU (E, N)
BIAS_PERIOD_A, BIAS_PERIOD_G = 600.0, 900.0
# biasdrift severity k = drift within 60 s in units of the filter's own Q-allowed random-walk sigma over 60 s (design s12.3):
#   sigma60_a = qba*sqrt(60) = 0.0155 m/s^2,  sigma60_g = qbg*sqrt(60) = 1.55e-4 rad/s   (Q_BA, Q_BG are the nominal values used in run_filter)
Q_BA, Q_BG, Q_WIN = 2e-3, 2e-5, 60.0
STAT_WINDOWS = ("init", "bias")             # detector windows: "init" = after init + burn-in; "bias" = additionally after the bias drift has fully ramped in
GATE_OFF_SUFFIX = "_ng"
UNHEALED_DEG = 10.0                         # a fork with |yaw error| > 10 deg counts as "not self-healed" (yaw90 / transpose reporting)
BIAS_ONSET, BIAS_RAMP = 300.0, 60.0           # s after trace start
GAP_MEAN_INTERVAL = 60.0
GAP_FIRST = 100.0                            # no gap in the first 100 s (initial static window / alignment)

# class -> (error category, severity grid).  FROZEN in C2_DESIGN.md s3; do not edit after the pilot starts.
FAULT_GRID = {
    "delay":     ("absorbed", (0.1, 0.2, 0.3, 0.5)),        # IMU stamped late by d s, not compensated
    "lever":     ("absorbed", (0.5, 1.0, 2.0, 4.0, 8.0, 16.0)),   # GNSS antenna |lever| m from the IMU point, direction LEVER_DIR, not compensated (8, 16 added in s12)
    "offset":    ("absorbed", (0.5, 1.0, 2.0, 4.0, 8.0, 16.0)),   # constant ENU position bias, m, direction OFFSET_DIR (8, 16 added in s12)
    "colorR":    ("absorbed", (5.0, 15.0, 45.0, 120.0)),    # variance-preserving GM share COLOR_W with correlation time tau s
    "qscale":    ("confound", (0.1, 0.3, 3.0, 10.0)),       # filter Q / true Q
    "rscale":    ("confound", (0.5, 1.5, 2.5, 4.0)),        # true GNSS noise sd / calibrated R sd (filter R unchanged)
    "biasdrift": ("visible",  (1, 3, 6, 16)),               # k = 60 s drift in units of the Q-allowed sigma (bias_amplitudes): unmodelled sinusoidal accel+gyro bias drift
    "gap":       ("visible",  (0.5, 1.0, 2.0, 4.0)),        # unflagged IMU gap length s, one per ~60 s, bridged by linear interpolation
    "transpose": ("binary",   (1,)),                        # gravity_align returns the transpose (the 2020 bug)
    "yaw90":     ("binary",   (1,)),                        # initial heading convention error of +90 deg after alignment
}
PILOT_VALS = {"delay": (0.2, 0.5), "lever": (1.0, 4.0), "offset": (1.0, 4.0), "colorR": (15.0, 120.0), "qscale": (0.3, 10.0),
              "rscale": (1.5, 4.0), "biasdrift": (6, 16), "gap": (1.0, 4.0), "transpose": (1,), "yaw90": (1,)}
TOP_VAL = {k: v[1][-1] for k, v in FAULT_GRID.items()}
R_SETTINGS = {"cal": 1.0, "cons": 4.0}     # variance multipliers; "rstar" is tuned per run
# "<setting>_ng" (e.g. cal_ng, rstar_ng) = the same R setting with the innovation gate switched OFF (G0's inject.py has no gate).
FORK_COLS = (["t", "e0", "yaw_err", "spd", "dgap", "in_eff", "nrej_cum", "nupd_cum"] + [f"err{T}" for T in KEEP_T] + [f"nees{T}" for T in KEEP_T] + [f"cov{T}" for T in KEEP_T])


def parse_setting(s):
    """'cal' -> ('cal', True); 'rstar_ng' -> ('rstar', False)."""
    if s.endswith(GATE_OFF_SUFFIX):
        return s[:-len(GATE_OFF_SUFFIX)], False
    return s, True


def eff_window(cls):
    """Detector statistics window in force for a fault class: biasdrift is only active from the end of its ramp-in, every other class from init + burn-in."""
    return "bias" if cls == "biasdrift" else "init"


def bias_amplitudes(k):
    """(accel amplitude m/s^2, gyro amplitude rad/s) of the sinusoidal drift whose largest change within Q_WIN = 60 s equals k times the Q-allowed random-walk sigma
    sigma60 = q*sqrt(60).  A sinusoid of amplitude A and period P changes by at most 2*A*sin(pi*60/P) in 60 s."""
    sa, sg = Q_BA * np.sqrt(Q_WIN), Q_BG * np.sqrt(Q_WIN)
    return (k * sa / (2 * np.sin(np.pi * Q_WIN / BIAS_PERIOD_A)), k * sg / (2 * np.sin(np.pi * Q_WIN / BIAS_PERIOD_G)))


def fault(cls="none", val=None):
    return dict(cls=cls, val=val, label="base" if cls == "none" else f"{cls}:{val:g}")


def pilot_faults(top_only=False):
    out = []
    for c, vals in PILOT_VALS.items():
        for v in (vals[-1:] if top_only else vals):
            out.append(fault(c, v))
    return out


# --------------------------------------------------------------------------------------------------- noise models
def load_noise_pool(d):
    """dict date -> list of (n,2) WLS-minus-SPAN residual series (E,N, m, 1 Hz).  Reads resid_dev__<drive>__<phone>.npz (key e_span) in directory d, or
    the compact bundle resid_dev_espan.npz (one array per '<drive>__<phone>') that scripts/c2_build_kernel.py packs for Kaggle."""
    pool = {}
    bundle = os.path.join(d, "resid_dev_espan.npz")
    if os.path.exists(bundle):
        z = np.load(bundle)
        items = [(k.split("__")[0], z[k]) for k in sorted(z.files)]
    else:
        items = [(os.path.basename(f).split("__")[1], np.load(f)["e_span"]) for f in sorted(glob.glob(os.path.join(d, "resid_dev__*.npz")))]
    for drv, e in items:
        e = np.asarray(e, float)
        pool.setdefault(drv[:10], []).append(e[np.isfinite(e).all(1)])
    return pool


def block_bootstrap(rng, n, series, block=int(BLOCK_S)):
    out = np.empty((n, 2)); i = 0
    while i < n:
        s = series[rng.integers(len(series))]
        j = rng.integers(0, max(len(s) - block, 1)); b = s[j:j + block]
        m = min(len(b), n - i); out[i:i + m] = b[:m]; i += m
    return out


def vel_noise(rng, n, sd, tau=VEL_TAU, block=int(BLOCK_S)):
    """Gauss-Markov (sd per axis, correlation time tau) times a per-block scale mixture (heavy tail); unit-variance normalised."""
    g = gm_noise(n, 1.0, tau, rng, dim=2) * np.asarray(sd)[None, :]
    nb = n // block + 1
    f = np.where(rng.random(nb) < TAIL_P, TAIL_MULT, 1.0) / np.sqrt(1 - TAIL_P + TAIL_P * TAIL_MULT ** 2)
    return g * np.repeat(f, block)[:n, None]


def load_R(path):
    from .rtable import load_R_table
    T = load_R_table(path)
    p = T.R("dev2020", "ALL", "pos", source="WLS-SPAN")      # (E, N, nan)
    v = T.R("dev2020", "ALL", "vel", source="DOP-GT1Hz")     # (E, N)
    return dict(pos=np.array([p[0], p[1], SIG_PZ ** 2]), vel=np.asarray(v, float))


# --------------------------------------------------------------------------------------------------- world
def load_truth_span(drv, ph, tend=1500.0, lam=1.0, raw=None, derived=None, t_off=0.0):
    g = load_span(drv, ph, raw, derived)
    o = g[0, 1:4]; P = enu(g[:, 1], g[:, 2], g[:, 3], o)
    t0 = float(g[0, 0]) + 5.0 + t_off; t1 = min(float(g[-1, 0]) - 5.0, t0 + tend)
    return truth_from_arrays(g[:, 0], P, t0, t1, np.radians(o[0]), lam)


def pick_phone(drv, raw=None):
    from .paths import raw_dir
    d = (raw or raw_dir()) / "training" / drv
    for ph in ("Pixel4", "Mi8", "Pixel4XL", "Pixel4XLModded"):
        if (d / f"SPAN_{ph}_10Hz.nmea").exists():
            return ph
    raise FileNotFoundError(drv)


def list_drives(raw=None):
    from .paths import raw_dir
    return sorted(p.name for p in ((raw or raw_dir()) / "training").iterdir() if p.is_dir())


class World:
    """Everything shared by all cells of one (drive, seed): truth, fault-free IMU, GNSS truth samples and the noise draws."""


def make_world(drv, ph, seed, *, pool, rcal, tend=1500.0, mount="asym", truth=None, raw=None, derived=None, noise="boot", t_off=0.0, donor_rule="balanced"):
    """donor_rule="rng" (pilot only, reproduces the pilot data): donor date = first draw of rng([seed, 7001]) -> only ~8 distinct values over seeds, unbalanced;
    "balanced" (formal): index (crc32(drive) + seed) mod n_dates, so every donor date recurs evenly across seeds and drives.
    noise="boot": truth GNSS noise as in the module docstring.  noise="gauss": white Gaussian noise exactly matching the filter R (the G0
    world; used only to check that this simulator reproduces the G0 baseline coverage band)."""
    w = World(); w.drv, w.ph, w.seed, w.t_off = drv, ph, seed, t_off
    tr = dict(truth) if truth is not None else load_truth_span(drv, ph, tend, raw=raw, derived=derived, t_off=t_off)
    if truth is not None and tend:
        tr["t1"] = min(tr["t1"], tr["t0"] + tend)
    w.tr = tr
    w.mount = resolve_mount(mount, f"{drv}/{ph}/{seed}")
    w.A0, w.G0, w.tru = synth_imu(tr, seed, 1.0, 9.79, False, w.mount, ba0sd=WORLD_BA0SD, bg0sd=WORLD_BG0SD)
    t_lo = tr["t0"] + 10; t_hi = tr["t1"] - 1
    w.Tc = np.arange(np.ceil(t_lo), np.floor(t_hi), 1.0); n = len(w.Tc)
    pc, vc, _ = traj(tr, w.Tc); w.pc, w.vc = pc, vc
    w.th_c = w.tru["th"][np.clip(np.round((w.Tc - w.tru["t"][0]) * FS_HI).astype(int), 0, len(w.tru["th"]) - 1)]
    rng = np.random.default_rng([seed, 7001])
    dates = sorted(d for d in pool if d != drv[:10]) or sorted(pool)
    w.donor = dates[int(rng.integers(len(dates)))] if donor_rule == "rng" else dates[(zlib.crc32(drv.encode()) + seed) % len(dates)]
    w.noise = noise
    if noise == "gauss":
        w.boot = rng.standard_normal((n, 2)) * np.sqrt(rcal["pos"][:2])
        w.zn = rng.standard_normal(n) * SIG_PZ
        w.vn = rng.standard_normal((n, 2)) * np.sqrt(rcal["vel"])
    else:
        w.boot = block_bootstrap(rng, n, pool[w.donor])
        w.zn = rng.standard_normal(n) * SIG_PZ
        w.vn = vel_noise(rng, n, np.sqrt(rcal["vel"]))
    w.rcal = rcal
    w.rng_fault_seed = seed
    return w


# --------------------------------------------------------------------------------------------------- fault injection
def gap_starts(w, v):
    """Absolute start times (s) of the unflagged IMU gaps of length v for this world (deterministic in the world seed)."""
    rng = np.random.default_rng([w.seed, 7003]); s = w.tr["t0"] + GAP_FIRST; gaps = []
    while True:
        s += rng.exponential(GAP_MEAN_INTERVAL)
        if s > w.tr["t1"]:
            break
        gaps.append(s); s += v
    return gaps


def impose_imu(w, flt):
    """Fault-affected copies of the IMU arrays [t_ms, x, y, z]."""
    A = w.A0.copy(); G = w.G0.copy(); c, v = flt["cls"], flt["val"]
    if c == "delay":
        A[:, 0] += v * 1e3; G[:, 0] += v * 1e3
    elif c == "biasdrift":
        aa, ag = bias_amplitudes(float(v)); rng = np.random.default_rng([w.seed, 7002]); t = A[:, 0] / 1e3 - w.tr["t0"]
        ph_a = rng.uniform(0, 2 * np.pi, 3); ph_g = rng.uniform(0, 2 * np.pi, 3)
        on = np.clip((t - BIAS_ONSET) / BIAS_RAMP, 0.0, 1.0)[:, None]          # drift switches on after the usual alignment time
        A[:, 1:4] += on * aa * np.sin(2 * np.pi * t[:, None] / BIAS_PERIOD_A + ph_a)
        G[:, 1:4] += on * ag * np.sin(2 * np.pi * t[:, None] / BIAS_PERIOD_G + ph_g)
    elif c == "gap":
        gaps = gap_starts(w, v)

        def drop(X):
            t = X[:, 0] / 1e3; keep = np.ones(len(X), bool)
            for g0 in gaps:
                keep &= ~((t >= g0) & (t < g0 + v))
            return X[keep]
        A = drop(A); G = drop(G)
    return A, G


def impose_gnss(w, flt):
    """(Pc (n,3), Vm (n,2)) measured position / velocity at w.Tc under the fault."""
    c, v = flt["cls"], flt["val"]
    s = float(v) if c == "rscale" else 1.0
    noise = w.boot * s
    if c == "colorR":
        rng = np.random.default_rng([w.seed, 7004]); sd = w.boot.std(0)
        g = gm_noise(len(w.Tc), 1.0, float(v), rng, dim=2) * sd
        noise = np.sqrt(1 - COLOR_W) * noise + np.sqrt(COLOR_W) * g
    Pc = w.pc.copy(); Pc[:, :2] += noise; Pc[:, 2] += w.zn * s
    if c == "lever":
        lx, ly = LEVER_DIR[0] * v, LEVER_DIR[1] * v; cs, sn = np.cos(w.th_c), np.sin(w.th_c)
        Pc[:, 0] += cs * lx - sn * ly; Pc[:, 1] += sn * lx + cs * ly
    elif c == "offset":
        Pc[:, 0] += OFFSET_DIR[0] * v; Pc[:, 1] += OFFSET_DIR[1] * v
    Vm = w.vc[:, :2] + w.vn * s
    return Pc, Vm


@contextmanager
def transposed_alignment(on):
    """The 2020 retraction bug: gravity_align returns nav->body.  Patches the name init_hybrid resolves; the repo file is untouched."""
    if not on:
        yield
        return
    old = initialize.gravity_align
    initialize.gravity_align = lambda fm: old(fm).T
    try:
        yield
    finally:
        initialize.gravity_align = old


# --------------------------------------------------------------------------------------------------- prepare / run
def prepare(w, flt, fs=50.0):
    """Faulted data + frozen hybrid initialisation (independent of the R setting).  Returns a Prep dict, ok=False if there is no alignment."""
    A, G = impose_imu(w, flt); Pc, Vm = impose_gnss(w, flt)
    tt, Ai, Gi = resample(A, G, fs)
    with transposed_alignment(flt["cls"] == "transpose"):
        r = init_hybrid(tt, Ai, Gi, w.Tc, Vm, fs)
    gaps = [(g, g + float(flt["val"])) for g in gap_starts(w, flt["val"])] if flt["cls"] == "gap" else []
    prep = dict(w=w, flt=flt, gaps=gaps, tt=tt, Ai=Ai, Gi=Gi, Pc=Pc, Vm=Vm, fs=fs, init={k: v for k, v in r.items() if k != "R_est"}, ok="failed" not in r)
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


def stat_block(t, nis, al, sp, t0):
    """Detector statistics over the accepted updates with t >= t0."""
    m = t >= t0; n_, a_, s_ = nis[m], al[m], sp[m]
    corr = float(np.corrcoef(n_, s_)[0, 1]) if len(n_) > 10 and n_.std() > 0 and s_.std() > 0 else float("nan")
    return dict(n_upd=int(len(n_)), nis_mean=float(n_.mean()) if len(n_) else float("nan"), nis_med=float(np.median(n_)) if len(n_) else float("nan"),
                along_mean=float(np.nanmean(a_)) if np.isfinite(a_).any() else float("nan"), corr_nis_speed=corr)


def fork_array(forks):
    """(nfork, len(FORK_COLS)) float array of the per-fork records (columns FORK_COLS); cov<T> is 1.0/0.0 (NEES within the chi2(2) 95 % bound) or nan."""
    a = np.full((len(forks), len(FORK_COLS)), np.nan); ix = {c: i for i, c in enumerate(FORK_COLS)}
    for i, f in enumerate(forks):
        for k in ("t", "e0", "yaw_err", "spd", "dgap", "in_eff", "nrej_cum", "nupd_cum"):
            a[i, ix[k]] = f[k]
        for T, (e, nees) in f["rec"].items():
            a[i, ix[f"err{T}"]] = e; a[i, ix[f"nees{T}"]] = nees; a[i, ix[f"cov{T}"]] = float(nees <= C95)
    return a


def run_filter(prep, rv=1.0, *, gate=True, forks=True, init_sd=20.0, burn=120.0, tstart=150.0, every=60.0, T_out=60, p0_bg=np.radians(0.5), p0_ba=0.1):
    """Aided EKF over the trace with R = rv * R_cal (position and velocity), optional outage forks.  Returns dict(stats, forks)."""
    w, flt = prep["w"], prep["flt"]; fs = prep["fs"]; tt, Ai, Gi = prep["tt"], prep["Ai"], prep["Gi"]
    Pc, Vm, Tc, kb, ib = prep["Pc"], prep["Vm"], w.Tc, prep["kb"], prep["ib"]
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
    t_stat0 = tt[kb] + burn; t_eff0 = max(t_stat0, tr["t0"] + BIAS_ONSET + BIAS_RAMP); gaps = prep.get("gaps", []); t_l = []
    next_fork = max(tt[0] + tstart, tt[kb] + burn)
    for k in range(kb + 1, len(tt)):
        f.prop(Ai[k], Gi[k], 1 / fs); t = tt[k]
        while ci < len(Tc) and Tc[ci] <= t:
            z = Pc[ci] - f.p; S = Hp @ f.P @ Hp.T + Rp; S2 = S[:2, :2]; nis = float(z[:2] @ np.linalg.solve(S2, z[:2]))
            ok = (nis <= GATE_NIS) or (not gate)
            if ok or nrej >= MAXREJ:
                if ok and t >= t_stat0:
                    spd = float(np.hypot(f.v[0], f.v[1])); nis_l.append(nis); sp_l.append(spd); t_l.append(t)
                    if spd > 2.0:
                        u = f.v[:2] / spd; al_l.append(float(u @ z[:2] / np.sqrt(u @ S2 @ u)))
                    else:
                        al_l.append(np.nan)
                f.update(z, Hp, Rp); nrej = 0; nupd += 1
            else:
                nrej += 1; nrej_tot += 1
            f.update(Vm[ci] - f.v[:2], Hv, Rv); ci += 1
        if forks and t >= next_fork and t + T_out < tt[-1] - 1:
            next_fork = t + every
            pk_, vk, _ = traj(tr, np.array([t]))
            if np.hypot(*vk[0, :2]) < 3:
                continue
            g = f.copy(); n = int(T_out * fs); rec = {}
            i_ = int(np.argmin(np.abs(tru["t"] - t))); yaw_e = yaw_error_deg(Rz(tru["th"][i_]) @ tru["Rm"], f.R)
            e0 = float(np.linalg.norm(pk_[0, :2] - f.p[:2]))
            tn = t + np.arange(1, n + 1) / fs; pn, _, _ = traj(tr, tn)
            for j in range(1, n + 1):
                g.prop(Ai[k + j], Gi[k + j], 1 / fs)
                if j % 50 == 0:
                    et = pn[j - 1, :2] - g.p[:2]; T = j // 50
                    if T in KEEP_T:
                        rec[T] = (float(np.linalg.norm(et)), float(et @ np.linalg.solve(g.P[0:2, 0:2], et)))
            ends = [ge for gs, ge in gaps if gs <= t]
            dgap = float(t - min(max(ends), t)) if ends else float("nan")          # time since the end of the most recent gap (0 while inside one)
            recs.append(dict(t=float(t - tt[0]), e0=e0, yaw_err=yaw_e, spd=float(np.hypot(*vk[0, :2])), dgap=dgap, in_eff=float(t >= (t_eff0 if flt["cls"] == "biasdrift" else t_stat0)),
                             nrej_cum=int(nrej_tot), nupd_cum=int(nupd), rec=rec))
    t_a = np.array(t_l); nis_a = np.array(nis_l); al_a = np.array(al_l); sp_a = np.array(sp_l)
    st = stat_block(t_a, nis_a, al_a, sp_a, -np.inf); st["n_rej"] = int(nrej_tot)
    sw = {"init": st, "bias": stat_block(t_a, nis_a, al_a, sp_a, t_eff0)}
    return dict(stats=st, stats_win=sw, forks=recs, fork_arr=fork_array(recs))


def coverage(forks, T):
    v = [f["rec"][T][1] <= C95 for f in forks if T in f["rec"]]
    return float(np.mean(v)) if v else float("nan")


def tune_rstar(eval_fn, rv0=1.0, tol=0.03, max_it=6, lo=0.02, hi=500.0):
    """Find rv with mean NIS = 2 (NIS=1 per dof) by log-log secant.  eval_fn(rv) -> mean NIS (nan => give up).
    Returns (rv, nis, converged, n_eval)."""
    pts = []; rv = rv0; best = None
    for i in range(max_it):
        m = eval_fn(rv)
        if not np.isfinite(m) or m <= 0:
            return rv, float("nan"), False, i + 1
        pts.append((np.log(rv), np.log(m / 2.0)))
        if best is None or abs(pts[-1][1]) < abs(best[1]):
            best = (rv, pts[-1][1], m)
        if abs(m / 2.0 - 1) < tol:
            return rv, float(m), True, i + 1
        x1, y1 = pts[-1]
        slope = -1.0
        if len(pts) > 1:
            x0, y0 = pts[-2]
            if abs(x1 - x0) > 1e-9 and (y1 - y0) / (x1 - x0) < -0.1:
                slope = (y1 - y0) / (x1 - x0)
        x = x1 - y1 / slope
        x = float(np.clip(x, x1 - np.log(10), x1 + np.log(10)))
        rv = float(np.clip(np.exp(x), lo, hi))
    return best[0], float(best[2]), False, max_it


OFFSETS = (0.0, 300.0, 600.0, 900.0)
PROBE_SEED = 90001


def choose_offset(drv, ph, *, pool, rcal, tend=1500.0, raw=None, derived=None, noise="boot", offsets=OFFSETS):
    """Window start (s after SPAN start+5) = the first of OFFSETS whose FAULT-FREE probe world (seed PROBE_SEED, never used in an analysis) passes the
    frozen init gate (accepted).  Depends on the drive only -- not on any fault outcome.  Returns (offset, accepted_any)."""
    for o in offsets:
        try:
            w = make_world(drv, ph, PROBE_SEED, pool=pool, rcal=rcal, tend=tend, raw=raw, derived=derived, noise=noise, t_off=o)
        except Exception:
            continue
        if w.tr["t1"] - w.tr["t0"] < 0.6 * tend:
            continue
        p = prepare(w, fault())
        if p["ok"] and p["init"]["accepted"]:
            return o, True
    return offsets[0], False


def cell_record(prep, setting, rv, run, extra=None):
    w, flt = prep["w"], prep["flt"]
    fk = run["forks"]
    ef = [f for f in fk if f["in_eff"]]
    ya = np.array([abs(f["yaw_err"]) for f in fk])
    r = dict(drive=w.drv, seed=w.seed, noise=w.noise, t_off=w.t_off, cls=flt["cls"], val=flt["val"], label=flt["label"], setting=setting, rv=float(rv), donor=w.donor,
             gate=parse_setting(setting)[1], init=prep["init"], stats=run["stats"], stats_win=run["stats_win"], nfork=len(fk), cov={T: coverage(fk, T) for T in KEEP_T},
             cov_eff={T: coverage(ef, T) for T in KEEP_T}, nfork_eff=len(ef), fork_arr=run["fork_arr"],
             unhealed_rate=float((ya > UNHEALED_DEG).mean()) if len(ya) else float("nan"),
             yaw_fork_med=float(np.median([abs(f["yaw_err"]) for f in fk])) if fk else float("nan"),
             e0_med=float(np.median([f["e0"] for f in fk])) if fk else float("nan"))
    if extra:
        r.update(extra)
    return r


def run_world(drv, ph, seed, plan, *, pool, rcal, tend=1500.0, mount="asym", truth=None, raw=None, derived=None, noise="boot", t_off=None, donor_rule="balanced", **kw):
    """All cells of one world.  plan = list of (fault dict, [settings]) with settings in {'cal','cons','rstar'}.
    Cells for settings that need no fork (baseline-only calibration) are expressed by plan entries with forks=False in kw['nofork'] set."""
    if t_off is None:
        t_off = 0.0 if truth is not None else choose_offset(drv, ph, pool=pool, rcal=rcal, tend=tend, raw=raw, derived=derived, noise=noise)[0]
    w = make_world(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, mount=mount, truth=truth, raw=raw, derived=derived, noise=noise, t_off=t_off, donor_rule=donor_rule)
    out = []; nofork = kw.pop("nofork", False)
    for flt, settings in plan:
        prep = prepare(w, flt)
        if not prep["ok"]:
            out.append(dict(drive=drv, seed=seed, cls=flt["cls"], val=flt["val"], label=flt["label"], setting="all", init=prep["init"], failed=True))
            continue
        for s in settings:
            sb, gate = parse_setting(s)
            if sb == "rstar":
                cache = {}

                def ev(rv):
                    cache[rv] = run_filter(prep, rv, gate=gate, forks=False, **kw)
                    return cache[rv]["stats"]["nis_mean"]
                rv, m, conv, nev = tune_rstar(ev)
                run = run_filter(prep, rv, gate=gate, forks=not nofork, **kw) if np.isfinite(m) else cache[rv]
                out.append(cell_record(prep, s, rv, run, dict(rstar_conv=bool(conv), rstar_nev=nev, rstar_nis_tuned=m)))
            else:
                rv = R_SETTINGS[sb]
                out.append(cell_record(prep, s, rv, run_filter(prep, rv, gate=gate, forks=not nofork, **kw)))
    return out
