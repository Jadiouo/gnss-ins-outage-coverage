"""1 Hz WLS position source (device_gnss.csv WlsPosition*EcefMeters) helpers: loading, residual statistics, coloured-noise model.
Pure numpy/pandas-free except `read_wls_gt` (needs pandas, imported lazily; used in the Kaggle kernel only)."""
import numpy as np

A_E = 6378137.0
F_E = 1 / 298.257223563
E2 = F_E * (2 - F_E)


def ecef2lla(x, y, z):
    """ECEF (m) -> (lat deg, lon deg, h m), Bowring iteration."""
    x, y, z = map(np.asarray, (x, y, z))
    lon = np.arctan2(y, x); p = np.hypot(x, y); lat = np.arctan2(z, p * (1 - E2))
    for _ in range(6):
        N = A_E / np.sqrt(1 - E2 * np.sin(lat) ** 2); h = p * np.cos(lat) + z * np.sin(lat) - A_E ** 2 / N
        lat = np.arctan2(z, p * (1 - E2 * N / (N + h)))
    N = A_E / np.sqrt(1 - E2 * np.sin(lat) ** 2); h = p * np.cos(lat) + z * np.sin(lat) - A_E ** 2 / N
    return np.degrees(lat), np.degrees(lon), h


def read_wls_gt(base):
    """base = <trace dir> with device_gnss.csv and ground_truth.csv (GSDC 2022/23 layout).
    Returns (tw, lat_w, lon_w, h_w), (tg, lat_g, lon_g, h_g); times are unix seconds, one row per epoch, sorted."""
    import pandas as pd
    dg = pd.read_csv(f"{base}/device_gnss.csv", usecols=["utcTimeMillis", "WlsPositionXEcefMeters", "WlsPositionYEcefMeters", "WlsPositionZEcefMeters"])
    dg = dg.dropna().drop_duplicates("utcTimeMillis").sort_values("utcTimeMillis")
    la, lo, h = ecef2lla(dg.WlsPositionXEcefMeters.values, dg.WlsPositionYEcefMeters.values, dg.WlsPositionZEcefMeters.values)
    gt = pd.read_csv(f"{base}/ground_truth.csv").sort_values("UnixTimeMillis")
    return ((dg.utcTimeMillis.values / 1e3, la, lo, h),
            (gt.UnixTimeMillis.values / 1e3, gt.LatitudeDegrees.values, gt.LongitudeDegrees.values, gt.AltitudeMeters.values))


def acf(x, lags):
    """Sample autocorrelation of a 1-D series (mean removed) at integer lags (NaN-free input assumed)."""
    x = np.asarray(x, float); x = x - x.mean(); d = np.sum(x * x)
    return [float(np.sum(x[:-l] * x[l:]) / d) if l < len(x) and d > 0 else float("nan") for l in lags]


def efold_time(r1, dt=1.0):
    """Gauss-Markov time constant from lag-1 autocorrelation: rho = exp(-dt/tau)."""
    return float(-dt / np.log(r1)) if 0 < r1 < 1 else float("nan")


def resid_stats(e):
    """e (n,2) horizontal residual in ENU (m). Returns dict of sd per axis, horizontal RMS/median/p95/p99, excess kurtosis (pooled axes),
    acf lag 1/5/10 (mean over axes) and GM tau."""
    e = np.asarray(e, float); h = np.hypot(e[:, 0], e[:, 1])
    z = (e - e.mean(0)) / e.std(0); k = float(np.mean(z ** 4) - 3)
    a = np.mean([acf(e[:, i], (1, 5, 10)) for i in range(2)], 0)
    return dict(n=len(e), sd_e=float(e[:, 0].std()), sd_n=float(e[:, 1].std()), mean_e=float(e[:, 0].mean()), mean_n=float(e[:, 1].mean()),
                h_rms=float(np.sqrt(np.mean(h ** 2))), h_med=float(np.median(h)), h_p95=float(np.percentile(h, 95)), h_p99=float(np.percentile(h, 99)),
                ex_kurt=k, acf1=float(a[0]), acf5=float(a[1]), acf10=float(a[2]), tau=efold_time(a[0]))


def gm_noise(n, sd, tau, rng, dim=2, dt=1.0):
    """Stationary first-order Gauss-Markov noise, marginal sd, correlation exp(-dt/tau). Returns (n, dim)."""
    r = np.exp(-dt / tau); w = rng.standard_normal((n, dim)); x = np.empty((n, dim)); x[0] = w[0]
    for i in range(1, n):
        x[i] = r * x[i - 1] + np.sqrt(1 - r * r) * w[i]
    return x * sd


def wls_error_model(resid_series, dt=1.0):
    """Empirical-covariance noise model from real residual series [(n,2),...]: returns (sd, acf_vector up to lag 30) pooled over series/axes."""
    L = 31; num = np.zeros(L); den = 0.0
    for e in resid_series:
        for i in range(2):
            x = e[:, i] - e[:, i].mean()
            den += np.sum(x * x) / len(x)
            for l in range(L):
                num[l] += np.sum(x[:len(x) - l] * x[l:]) / len(x)
    return float(np.sqrt(den / (2 * len(resid_series)))), num / num[0]


DOP_COLS = ["utcTimeMillis", "Svid", "ConstellationType", "SignalType", "Cn0DbHz", "PseudorangeRateMetersPerSecond", "PseudorangeRateUncertaintyMetersPerSecond",
            "SvVelocityXEcefMetersPerSecond", "SvVelocityYEcefMetersPerSecond", "SvVelocityZEcefMetersPerSecond", "SvPositionXEcefMeters", "SvPositionYEcefMeters",
            "SvPositionZEcefMeters", "SvClockDriftMetersPerSecond", "WlsPositionXEcefMeters", "WlsPositionYEcefMeters", "WlsPositionZEcefMeters"]


def doppler_velocity(path, el_min_deg=10.0, cn0_min=15.0, sig_max=1.0):
    """Receiver ECEF velocity per epoch from Doppler (PseudorangeRate) of device_gnss.csv:  y = PRR - u.v_sv + SvClockDrift = -u.v_rx + b
    (u: unit LOS rx->sv from the epoch's WLS position; b: receiver clock drift, one unknown).  IRLS with 1/sigma^2 weights, 3-sigma-ish rejection.
    Returns (t unix s, V ecef (n,3), n_sat (n,), rms resid (n,)).  Epochs with < 6 usable measurements are dropped."""
    import pandas as pd
    df = pd.read_csv(path, usecols=lambda c: c in DOP_COLS + ["MessageType"])
    df = df[df.MessageType == "Raw"].dropna(subset=["PseudorangeRateMetersPerSecond", "SvVelocityXEcefMetersPerSecond", "WlsPositionXEcefMeters", "SvPositionXEcefMeters"])
    if "SvClockDriftMetersPerSecond" not in df: df["SvClockDriftMetersPerSecond"] = 0.0
    df = df[(df.Cn0DbHz >= cn0_min) & (df.PseudorangeRateUncertaintyMetersPerSecond < sig_max)]
    T = []; V = []; N = []; S = []
    for t, g in df.groupby("utcTimeMillis"):
        r = g[["WlsPositionXEcefMeters", "WlsPositionYEcefMeters", "WlsPositionZEcefMeters"]].values[0]
        sp = g[["SvPositionXEcefMeters", "SvPositionYEcefMeters", "SvPositionZEcefMeters"]].values; sv = g[["SvVelocityXEcefMetersPerSecond", "SvVelocityYEcefMetersPerSecond", "SvVelocityZEcefMetersPerSecond"]].values
        d = sp - r; rng = np.linalg.norm(d, axis=1); u = d / rng[:, None]
        la, lo, _ = ecef2lla(*r); up = np.array([np.cos(np.radians(la)) * np.cos(np.radians(lo)), np.cos(np.radians(la)) * np.sin(np.radians(lo)), np.sin(np.radians(la))])
        el = np.degrees(np.arcsin(u @ up)); k = el > el_min_deg
        if k.sum() < 6: continue
        u = u[k]; y = (g.PseudorangeRateMetersPerSecond.values[k] - (u * sv[k]).sum(1) + g.SvClockDriftMetersPerSecond.values[k])
        w = 1 / np.maximum(g.PseudorangeRateUncertaintyMetersPerSecond.values[k], 0.05) ** 2
        H = np.c_[-u, np.ones(len(u))]; keep = np.ones(len(y), bool)
        for _ in range(4):
            if keep.sum() < 5: break
            x = np.linalg.lstsq(H[keep] * np.sqrt(w[keep])[:, None], y[keep] * np.sqrt(w[keep]), rcond=None)[0]
            res = y - H @ x; s = max(1.4826 * np.median(np.abs(res[keep])), 0.1); keep = np.abs(res) < 3 * s
        if keep.sum() < 5: continue
        T.append(t / 1e3); V.append(x[:3]); N.append(int(keep.sum())); S.append(float(np.sqrt(np.mean(res[keep] ** 2))))
    return np.array(T), np.array(V).reshape(-1, 3), np.array(N), np.array(S)


def ecef_vel_to_enu(V, lat_deg, lon_deg):
    la, lo = np.radians(lat_deg), np.radians(lon_deg)
    E = np.array([-np.sin(lo), np.cos(lo), 0.0]); Nn = np.array([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)])
    return np.c_[V @ E, V @ Nn]


# ------------------------------------------------------------------ velocity source selection (delay / init estimators)
VEL_SRCS = ("posdiff", "doppler", "truth")


def vel_posdiff(Tc, P, gap=2.5):
    """Horizontal velocity (n,2) from positions P (n,>=2) at epochs Tc (s) by central difference of the neighbouring epochs
    (one-sided next to a gap > `gap` s or at the ends; 0 for an isolated epoch -- never NaN, so downstream unwrap/hypot stay finite)."""
    Tc = np.asarray(Tc, float); P = np.asarray(P, float)[:, :2]; n = len(Tc); V = np.zeros((n, 2))
    if n < 2:
        return V
    dt = np.diff(Tc); ok = (dt > 0) & (dt <= gap); vf = np.zeros((n, 2)); vb = np.zeros((n, 2))
    d = np.where(ok, dt, 1.0)[:, None]
    seg = np.where(ok[:, None], (P[1:] - P[:-1]) / d, 0.0)
    has_f = np.r_[ok, False]; has_b = np.r_[False, ok]
    vf[:-1] = seg; vb[1:] = seg
    cen = np.zeros((n, 2)); both = has_f & has_b
    if n > 2:
        c = (P[2:] - P[:-2]) / np.maximum(Tc[2:] - Tc[:-2], 1e-9)[:, None]
        cen[1:-1] = c
    V = np.where(both[:, None], cen, np.where(has_f[:, None], vf, np.where(has_b[:, None], vb, 0.0)))
    return V


def pick_velocity(src, Tc, Vm=None, P=None, Vdop=None, Vtruth=None):
    """Velocity (n,2) at GNSS epochs Tc for the delay / initialisation estimators.
    src None      : legacy -- return Vm unchanged (old behaviour, G0 numbers unchanged)
    src 'posdiff' : central difference of the GNSS positions P (n,>=2)
    src 'doppler' : Vdop (n,2), Doppler-derived receiver velocity in nav (ENU) axes
    src 'truth'   : Vtruth (n,2), reference velocity (oracle; audit / upper bound only)"""
    if src is None:
        return Vm
    if src == "posdiff":
        if P is None:
            raise ValueError("vel_src='posdiff' needs P")
        return vel_posdiff(Tc, P)
    if src == "doppler":
        if Vdop is None:
            raise ValueError("vel_src='doppler' needs Vdop")
        return np.asarray(Vdop, float)[:, :2]
    if src == "truth":
        if Vtruth is None:
            raise ValueError("vel_src='truth' needs Vtruth")
        return np.asarray(Vtruth, float)[:, :2]
    raise ValueError(f"unknown velocity source {src!r}; choose from {VEL_SRCS} or None")
