"""C2 supplementary exploratory analyses -- library.  EXPLORATORY / post hoc, not part of C2 §12 preregistration.
Nothing under src/coast is modified: this file wraps / copies the C2 pipeline pieces it needs to switch (a) the resampler (item 1, 4), (b) record the innovation
series (item 2) and (c) replace the IMU by irregularly stamped synthetic IMU (item 4).  With resampler="bin" and regular IMU, prepare_ex / run_filter_ex are
numerically the same computation as coast.c2.prepare / run_filter (checked in the run: stats vs runs/c2_formal_20261025 and in tests)."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np

from coast import c2, initialize
from coast.ekf import EKF, Rz, resample
from coast.resamp import resample_integral
from coast.synth import traj
from coast.initialize import init_hybrid, yaw_error_deg

# ------------------------------------------------------------------------------------------------------------------ irregular IMU (item 4)
GYRO_DT_MS = (19, 20)          # real Uncal gyro (Pixel4 2022): dt alternates 19 / 20 ms, runs/imu_rate_20261025/out/imu_rate/table.md (gyro dt p5-p95 19.0-20.0 ms)
GYRO_P19 = 0.725               # P(dt = 19 ms) such that the mean rate = 1/(0.725*19+0.275*20) ms = 51.9 Hz (table: Pixel4 2022 mean-rate median 51.88 Hz)
ACC_DT_MS = (16, 17)           # accelerometer: ~61 Hz (table 2022 accel 59-63 Hz); P(17 ms) = 0.35 -> 61.2 Hz
ACC_P17 = 0.35


def irregular_stamps(t0, t1, rng, dts_ms=GYRO_DT_MS, p_first=GYRO_P19):
    """Time stamps (s) in [t0, t1): successive gaps are dts_ms[0] with probability p_first, else dts_ms[1] (i.i.d.)."""
    n = int(np.ceil((t1 - t0) / (min(dts_ms) / 1e3))) + 2
    dt = np.where(rng.random(n) < p_first, dts_ms[0], dts_ms[1]) / 1e3
    t = t0 + np.cumsum(dt) - dt[0]
    return t[t < t1]


def irregularize(X, stamps):
    """X rows [t_ms, x, y, z] on a (fine, regular) grid -> rows at `stamps` (s).  Each sample is the MEAN rate of X over the cell between the midpoints to the
    neighbouring stamps, i.e. the raw samples integrate exactly to the angle (gyro) / velocity (accel) of the fine signal -- how a rate sensor with an internal
    integrator reports.  Stamp k carries cell k's mean."""
    t = X[:, 0] / 1e3; Y = X[:, 1:4]
    th = np.vstack([np.zeros(3), np.cumsum(0.5 * (Y[1:] + Y[:-1]) * np.diff(t)[:, None], 0)])
    mid = 0.5 * (stamps[1:] + stamps[:-1])
    b = np.r_[stamps[0] - 0.5 * (stamps[1] - stamps[0]), mid, stamps[-1] + 0.5 * (stamps[-1] - stamps[-2])]
    out = np.empty((len(stamps), 4)); out[:, 0] = stamps * 1e3
    for j in range(3):
        out[:, 1 + j] = np.diff(np.interp(b, t, th[:, j])) / np.diff(b)
    return out


def make_irregular(w, seed):
    """In place: replace the world's fault-free IMU arrays w.A0 / w.G0 by irregularly stamped ones (gyro ~51.9 Hz 19/20 ms, accel ~61 Hz 16/17 ms).
    The underlying 200 Hz signal and noise draws are the world's own, so regular and irregular versions of one world differ only in sampling."""
    t0 = max(w.A0[0, 0], w.G0[0, 0]) / 1e3 + 0.05; t1 = min(w.A0[-1, 0], w.G0[-1, 0]) / 1e3 - 0.05
    sg = irregular_stamps(t0, t1, np.random.default_rng([seed, 8801]))
    sa = irregular_stamps(t0, t1, np.random.default_rng([seed, 8802]), ACC_DT_MS, 1 - ACC_P17)
    w.G0 = irregularize(w.G0, sg); w.A0 = irregularize(w.A0, sa)
    return w


def stamp_stats(stamps, fs=50.0, t_start=None):
    """Rate and bin occupancy of a stamp vector on the 50 Hz bin grid used by ekf.resample: (mean Hz, empty-bin share, 2+-sample-bin share)."""
    t0 = stamps[0] if t_start is None else t_start
    idx = np.floor((stamps - t0) * fs).astype(int); n = idx.max() + 1
    c = np.bincount(idx, minlength=n)
    return float(1 / np.mean(np.diff(stamps))), float((c == 0).mean()), float((c >= 2).mean())


# ------------------------------------------------------------------------------------------------------------------ pipeline copies with switches
def do_resample(A, G, fs, resampler):
    if resampler == "bin":
        return resample(A, G, fs)
    if resampler == "integral":
        return resample_integral(A, G, fs)             # exact="G" (the C3 default: gyro integral-preserving, accel binned)
    if resampler == "integralAG":
        return resample_integral(A, G, fs, exact="AG")
    raise ValueError(resampler)


def prepare_ex(w, flt, fs=50.0, resampler="bin"):
    """coast.c2.prepare with the resampler switchable (identical for 'bin')."""
    A, G = c2.impose_imu(w, flt); Pc, Vm = c2.impose_gnss(w, flt)
    tt, Ai, Gi = do_resample(A, G, fs, resampler)
    with c2.transposed_alignment(flt["cls"] == "transpose"):
        r = init_hybrid(tt, Ai, Gi, w.Tc, Vm, fs)
    gaps = [(g, g + float(flt["val"])) for g in c2.gap_starts(w, flt["val"])] if flt["cls"] == "gap" else []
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


def run_filter_ex(prep, rv=1.0, *, gate=True, forks=True, init_sd=20.0, burn=120.0, tstart=150.0, every=60.0, T_out=60, p0_bg=np.radians(0.5), p0_ba=0.1):
    """coast.c2.run_filter plus a per-update record (accepted post-burn-in updates only, as the C2 detector statistics): t, NIS, standardised position innovation
    (E, N), bias estimates, bias chi2 (b' P_b^-1 b).  Same arithmetic and order of operations as c2.run_filter."""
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
    ci = ib + 1; recs = []; nrej = 0; nrej_tot = 0; nupd = 0
    L = {k: [] for k in ("t", "nis", "spd", "al", "ze", "zn", "chib", "ba", "bg")}
    t_stat0 = tt[kb] + burn; t_eff0 = max(t_stat0, tr["t0"] + c2.BIAS_ONSET + c2.BIAS_RAMP); gaps = prep.get("gaps", [])
    next_fork = max(tt[0] + tstart, tt[kb] + burn)
    for k in range(kb + 1, len(tt)):
        f.prop(Ai[k], Gi[k], 1 / fs); t = tt[k]
        while ci < len(Tc) and Tc[ci] <= t:
            z = Pc[ci] - f.p; S = Hp @ f.P @ Hp.T + Rp; S2 = S[:2, :2]; nis = float(z[:2] @ np.linalg.solve(S2, z[:2]))
            ok = (nis <= c2.GATE_NIS) or (not gate)
            if ok or nrej >= c2.MAXREJ:
                if ok and t >= t_stat0:
                    spd = float(np.hypot(f.v[0], f.v[1])); L["t"].append(t); L["nis"].append(nis); L["spd"].append(spd)
                    if spd > 2.0:
                        u = f.v[:2] / spd; L["al"].append(float(u @ z[:2] / np.sqrt(u @ S2 @ u)))
                    else:
                        L["al"].append(np.nan)
                    L["ze"].append(float(z[0] / np.sqrt(S2[0, 0]))); L["zn"].append(float(z[1] / np.sqrt(S2[1, 1])))
                    L["ba"].append(f.ba.copy()); L["bg"].append(f.bg.copy())
                    L["chib"].append(float(f.ba @ np.linalg.solve(f.P[9:12, 9:12], f.ba) + f.bg @ np.linalg.solve(f.P[12:15, 12:15], f.bg)))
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
                    if T in c2.KEEP_T:
                        rec[T] = (float(np.linalg.norm(et)), float(et @ np.linalg.solve(g.P[0:2, 0:2], et)))
            ends = [ge for gs, ge in gaps if gs <= t]
            dgap = float(t - min(max(ends), t)) if ends else float("nan")
            recs.append(dict(t=float(t - tt[0]), e0=e0, yaw_err=yaw_e, spd=float(np.hypot(*vk[0, :2])), dgap=dgap, in_eff=float(t >= (t_eff0 if flt["cls"] == "biasdrift" else t_stat0)),
                             nrej_cum=int(nrej_tot), nupd_cum=int(nupd), rec=rec))
    ser = {k: np.array(v, float) for k, v in L.items()}
    st = c2.stat_block(ser["t"], ser["nis"], ser["al"], ser["spd"], -np.inf); st["n_rej"] = int(nrej_tot)
    sw = {"init": st, "bias": c2.stat_block(ser["t"], ser["nis"], ser["al"], ser["spd"], t_eff0)}
    return dict(stats=st, stats_win=sw, forks=recs, fork_arr=c2.fork_array(recs), series=ser, t_stat0=float(t_stat0), t_eff0=float(t_eff0))


# ------------------------------------------------------------------------------------------------------------------ extra detectors (item 2)
WIN_S = 30.0
LAG_S = 60.0
Q_B = np.array([c2.Q_BA] * 3 + [c2.Q_BG] * 3)


def win_nis_max(t, nis, win=WIN_S):
    """Largest mean NIS over a trailing window of `win` s (windows must fit inside the record; nan if the record is shorter than one window)."""
    t = np.asarray(t, float); nis = np.asarray(nis, float)
    if len(t) < 3 or t[-1] - t[0] < win:
        return float("nan")
    c = np.r_[0.0, np.cumsum(nis)]; lo = np.searchsorted(t, t - win, side="right"); idx = np.arange(len(t)); ok = t - t[0] >= win
    m = (c[idx + 1] - c[lo]) / np.maximum(idx + 1 - lo, 1)
    return float(m[ok].max())


def lag1_autocorr(ze, zn, t, max_dt=1.5):
    """Lag-1 autocorrelation of the standardised position innovation, E and N averaged, using only pairs of consecutive updates <= max_dt s apart."""
    t = np.asarray(t, float); ok = np.diff(t) <= max_dt
    out = []
    for z in (np.asarray(ze, float), np.asarray(zn, float)):
        a, b = z[:-1][ok], z[1:][ok]
        if len(a) < 10 or a.std() == 0 or b.std() == 0:
            continue
        out.append(float(np.corrcoef(a, b)[0, 1]))
    return float(np.mean(out)) if out else float("nan")


def bias_drift_stat(t, ba, bg, t0, lag=LAG_S):
    """Mean over updates (t >= t0) of the squared 60-s change of the bias ESTIMATE in units of the filter's own random-walk sigma q*sqrt(60) (6 components).
    Under the filter's model the estimate cannot move by much more than that; an unmodelled sinusoidal drift is absorbed by the estimate and shows up here."""
    t = np.asarray(t, float); B = np.c_[ba, bg]
    if len(t) < 5:
        return float("nan")
    j = np.searchsorted(t, t - lag, side="right") - 1
    ok = (j >= 0) & (t >= t0) & (t - t[0] >= lag)
    if ok.sum() < 5:
        return float("nan")
    d = (B[ok] - B[j[ok]]) / (Q_B * np.sqrt(lag))
    return float(np.mean(d ** 2))


def detector_values(ser, t0):
    """All supplementary detector statistics over the accepted updates with t >= t0 (the C2 windows: 'init' -> t_stat0, 'bias' -> t_eff0)."""
    t = ser["t"]; m = t >= t0
    if m.sum() < 10:
        return dict(nis_mean=float("nan"), w30max=float("nan"), bias_chi2=float("nan"), bias_drift=float("nan"), ac1=float("nan"))
    return dict(nis_mean=float(ser["nis"][m].mean()), w30max=win_nis_max(t[m], ser["nis"][m]), bias_chi2=float(ser["chib"][m].mean()),
                bias_drift=bias_drift_stat(t, ser["ba"], ser["bg"], t0), ac1=lag1_autocorr(ser["ze"][m], ser["zn"][m], t[m]))


# ------------------------------------------------------------------------------------------------------------------ paired thresholds, pooled vs within donor (item 3)
def pair_thr(x, alpha=0.05):
    """5 % thresholds of a vector of seed-pair differences (same convention as c2_analysis._thr_from)."""
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2:
        return dict(n=int(len(x)), up=np.nan, dn=np.nan, lo=np.nan, hi=np.nan, sd=np.nan)
    return dict(n=int(len(x)), up=float(np.quantile(x, 1 - alpha)), dn=float(np.quantile(x, alpha)), lo=float(np.quantile(x, alpha / 2)),
                hi=float(np.quantile(x, 1 - alpha / 2)), sd=float(x.std(ddof=1)))


def rejects(x, t, mode):
    if not np.isfinite(x):
        return False
    return {"up": x > t["up"], "dn": x < t["dn"], "two": (x < t["lo"]) or (x > t["hi"])}[mode]


def within_donor_pair_diffs(runs):
    """runs = list of (drive, donor, x) of fault-free runs.  The drive effect is removed by centring x on the drive mean (all seeds); then, per donor, every
    ordered pair of DIFFERENT runs sharing that donor gives a difference.  Returns dict donor -> array of differences.  (Pairs from the same drive and the same
    donor are few -- donors recur every n_dates seeds -- so differences across drives are used after centring.)"""
    by_drv = {}
    for d, _, x in runs:
        if np.isfinite(x):
            by_drv.setdefault(d, []).append(x)
    mu = {d: float(np.mean(v)) for d, v in by_drv.items()}
    by_don = {}
    for d, don, x in runs:
        if np.isfinite(x):
            by_don.setdefault(don, []).append(x - mu[d])
    out = {}
    for don, v in by_don.items():
        v = np.asarray(v)
        out[don] = (v[:, None] - v[None, :])[~np.eye(len(v), dtype=bool)]
    return out
