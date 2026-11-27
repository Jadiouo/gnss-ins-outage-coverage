"""Initialisation (PLAN s0.2): last stationary window before motion -> gravity levelling + gyro bias; delta-v yaw alignment vs GNSS velocity.
Convention: returned R maps BODY -> NAV, so  R @ f_body  ~ (0, 0, +g) when static."""
import numpy as np

from .ekf import EKF
from .wls import pick_velocity


def gravity_align(fm):
    """Levelled attitude (arbitrary yaw) from a static mean specific-force vector fm (body frame).
    R maps body -> nav: rows are the nav x,y,z axes expressed in body coordinates, so R @ fm = (0,0,|fm|).
    (The 2020 retraction: np.c_[xb,yb,zb] here is the TRANSPOSE, i.e. nav -> body, and tilts 'up' by the attitude angle.)"""
    zb = fm / np.linalg.norm(fm)
    xb = np.cross([0, 1, 0], zb)
    if np.linalg.norm(xb) < 1e-9:           # phone y exactly vertical: choose another reference axis
        xb = np.cross([1, 0, 0], zb)
    xb /= np.linalg.norm(xb)
    yb = np.cross(zb, xb)
    return np.vstack([xb, yb, zb])


def up_error_deg(R, fm):
    """Angle (deg) between R @ fm (predicted 'up' in nav) and nav +z.  Must be < 1 deg for a static, levelled estimate."""
    u = R @ (fm / np.linalg.norm(fm))
    return float(np.degrees(np.arccos(np.clip(u[2], -1, 1))))


def yaw_error_deg(R_true, R_est):
    """Heading error (deg) of R_est relative to R_true (both body -> nav): rotation about nav z of Dm = R_true R_est^T."""
    Dm = R_true @ R_est.T
    return float(np.degrees(np.arctan2(Dm[1, 0] - Dm[0, 1], Dm[0, 0] + Dm[1, 1])))


def find_static(tt, Ai, Gi, Tc, Vm, fs=50.0, win=5.0, tmax=600.0, a_thr=0.5, g_thr=0.03, v_thr=0.5, vel_src=None, vel=None):
    """Index (end) of the LAST stationary window before the first sustained motion (GNSS speed > 1.5 m/s); window =
    accel std norm < a_thr, gyro std norm < g_thr, GNSS speed < v_thr.  Returns (k_end, ok).
    Falls back to the min-score window in the first tmax s (ok=False).  NOT the first 10 s.
    vel_src/vel: GNSS velocity source (None = Vm as given; see wls.pick_velocity)."""
    Vm = pick_velocity(vel_src, Tc, Vm, **(vel or {}))
    n = int(win * fs); sp = np.hypot(Vm[:, 0], Vm[:, 1]); mv = np.where(sp > 1.5)[0]
    t_move = Tc[mv[0]] if len(mv) else tt[0] + tmax
    kmax = int(min(len(tt) - n - 1, np.searchsorted(tt, min(t_move, tt[0] + tmax))))
    best = None; lastok = None
    for k in range(n, max(kmax, n + 1), int(fs)):
        a = Ai[k - n:k]; g = Gi[k - n:k]; sa = np.linalg.norm(a.std(0)); sg = np.linalg.norm(g.std(0)); tc = tt[k]
        j = int(np.clip(np.searchsorted(Tc, tc), 0, len(Tc) - 1)); st = sp[j] < v_thr
        sc = sa / a_thr + sg / g_thr
        if best is None or sc < best[0]:
            best = (sc, k)
        if sa < a_thr and sg < g_thr and st:
            lastok = k
    if lastok is not None:
        return lastok, True
    return (best[1] if best else n), False


def find_start_post_motion(tt, Tc, Vm, fs=50.0, N=20.0, onset=1.5, tmax=600.0, vel_src=None, vel=None):
    """Threshold-free start index (no static window needed): the sample N s after the first sustained motion (GNSS speed > onset, e.g. Doppler velocity).
    Levelling uses the 5 s that end there (the vehicle is moving: gravity + a small mean acceleration), gyro bias is NOT estimated (use bg0 = 0), and the
    delta-v yaw pairing starts from here.  Returns the grid index."""
    Vm = pick_velocity(vel_src, Tc, Vm, **(vel or {}))
    sp = np.hypot(Vm[:, 0], Vm[:, 1]); mv = np.where(sp > onset)[0]
    t0 = Tc[mv[0]] if len(mv) else tt[0] + tmax
    return int(np.clip(np.searchsorted(tt, t0 + N), int(5 * fs), len(tt) - 2))


def align_yaw(tt, Ai, Gi, R0, bg0, Tc, Vm, fs, k_start=0, t_first=10.0, tmin=60.0, tmax=450.0, sd_target=np.radians(4.0), n_mov=40, vel_src=None, vel=None):
    """Delta-v yaw alignment.  Attitude (gravity levelled, arbitrary yaw) is propagated with the gyro; IMU velocity increments over each 1 s
    GNSS interval (arbitrary-yaw nav frame) are matched with GNSS-velocity increments:  dv_gnss = Rz(psi) dv_imu + c.  Linear LS in (a,b,cx,cy)
    with Huber-style reweighting.  Returns dict(psi, sd, kb, R_tb, nmov, ci) or None.
    vel_src/vel: GNSS velocity source (None = Vm as given; see wls.pick_velocity)."""
    Vm = pick_velocity(vel_src, Tc, Vm, **(vel or {}))
    g0 = EKF(R0, np.zeros(3), np.zeros(3), 0, 0, 0, 0, np.eye(15) * 1e-9); g0.bg = bg0.copy()
    ci = int(np.searchsorted(Tc, tt[k_start] + t_first * 0)); snaps = []; out = None
    nxt = tt[k_start] + tmin
    for k in range(k_start + 1, len(tt)):
        g0.prop(Ai[k], Gi[k], 1 / fs); t = tt[k]
        while ci < len(Tc) and Tc[ci] <= t:
            snaps.append((ci, g0.v.copy(), g0.R.copy(), k)); ci += 1
        if t >= nxt or k == len(tt) - 1 or t - tt[k_start] >= tmax:
            nxt = t + 10
            fit = _fit_yaw(snaps, Vm)
            if fit is None:
                continue
            psi, sd, nm = fit
            out = dict(psi=psi, sd=sd, kb=snaps[-1][3], R_tb=snaps[-1][2], nmov=nm, ci=snaps[-1][0])
            if (sd <= sd_target and nm >= n_mov) or t - tt[k_start] >= tmax:
                break
    return out


def _fit_yaw(snaps, Vm):
    if len(snaps) < 30:
        return None
    idx = np.array([s[0] for s in snaps]); V = np.array([s[1][:2] for s in snaps])
    di = np.diff(V, axis=0); dg = np.diff(Vm[idx], axis=0); sp = np.hypot(Vm[idx, 0], Vm[idx, 1])
    mv = (np.minimum(sp[:-1], sp[1:]) > 1.0) & (np.diff(idx) == 1)
    ok = (np.diff(idx) == 1)
    di = di[ok]; dg = dg[ok]; mv = mv[ok]
    n = len(di); X = np.zeros((2 * n, 4)); y = np.zeros(2 * n)
    X[0::2, 0] = di[:, 0]; X[0::2, 1] = -di[:, 1]; X[0::2, 2] = 1; X[1::2, 0] = di[:, 1]; X[1::2, 1] = di[:, 0]; X[1::2, 3] = 1
    y[0::2] = dg[:, 0]; y[1::2] = dg[:, 1]
    w = np.ones(2 * n)
    for _ in range(3):
        sw = np.sqrt(w)[:, None]; beta = np.linalg.lstsq(X * sw, y * sw[:, 0], rcond=None)[0]
        r = y - X @ beta; s = 1.4826 * np.median(np.abs(r)) + 1e-6; w = np.minimum(1, 1.5 * s / (np.abs(r) + 1e-9))
    a, b = beta[0], beta[1]; sig2 = np.sum(w * r ** 2) / max(np.sum(w) - 4, 1)
    cov = sig2 * np.linalg.inv((X * w[:, None]).T @ X + 1e-9 * np.eye(4))
    mag = np.hypot(a, b); sd = np.sqrt(cov[1, 1] + cov[0, 0]) / np.sqrt(2) / max(mag, 1e-3)
    return float(np.arctan2(b, a)), float(sd), int(mv.sum())


# ---------------------------------------------------------------------------------------------------------------------
# FROZEN 2026-10-24: hybrid initialisation rule (G0c).  Changing ANY constant below requires an entry in
# research/phase3/stage4/PROGRESS.md (and invalidates the "confirmation set is run once with the frozen rule" claim).
# Rule: a static window (thr 0.2) if one is found, otherwise level on the 20 s after the first sustained motion and
# set gyro bias = 0; yaw by delta-v pairing against Doppler velocity; accept only if fit SD <= 10 deg and start <= 450 s.
# ---------------------------------------------------------------------------------------------------------------------
HYBRID_STATIC_A_THR = 0.2       # m/s^2   accel-std threshold of the static window ("thr0.2"); g_thr / v_thr / win stay find_static defaults
HYBRID_STATIC_G_THR = 0.03      # rad/s
HYBRID_STATIC_V_THR = 0.5       # m/s
HYBRID_STATIC_WIN = 5.0         # s
HYBRID_POST_N = 20.0            # s       fallback: level on the window ending N s after motion onset
HYBRID_POST_ONSET = 1.5         # m/s     motion onset speed
HYBRID_TMAX = 600.0             # s       search horizon for onset / static window
HYBRID_GATE_SD_DEG = 10.0       # deg     accept only if yaw-fit SD <= this ...
HYBRID_GATE_TSTART_S = 450.0    # s       ... and the alignment ended within this many s of the IMU start
HYBRID_VEL_SRC = "doppler"      # velocity used for onset, static test and delta-v pairing


def init_hybrid(tt, Ai, Gi, Tc, Vdop, fs=50.0):
    """FROZEN hybrid initialisation (see constants above).  tt, Ai, Gi: IMU on a uniform grid (any d_imu already compensated);
    Tc, Vdop: GNSS epochs and Doppler ENU velocity (n,2).
    Returns dict(accepted, R_est (body->nav), psi, sd_deg, t_start, branch ('static'|'post'), static_ok, ks, nmov) or dict(failed=why)."""
    w = int(HYBRID_STATIC_WIN * fs)
    ks, ok = find_static(tt, Ai, Gi, Tc, Vdop, fs, win=HYBRID_STATIC_WIN, tmax=HYBRID_TMAX, a_thr=HYBRID_STATIC_A_THR,
                         g_thr=HYBRID_STATIC_G_THR, v_thr=HYBRID_STATIC_V_THR, vel_src=HYBRID_VEL_SRC, vel=dict(Vdop=Vdop))
    if ok:
        branch = "static"
    else:
        ks = find_start_post_motion(tt, Tc, Vdop, fs, HYBRID_POST_N, HYBRID_POST_ONSET, HYBRID_TMAX, vel_src=HYBRID_VEL_SRC, vel=dict(Vdop=Vdop))
        branch = "post"
    if ks < w:
        return dict(failed="window before trace start")
    R0 = gravity_align(Ai[ks - w:ks].mean(0))
    bg0 = Gi[ks - w:ks].mean(0) if branch == "static" else np.zeros(3)
    al = align_yaw(tt, Ai, Gi, R0, bg0, Tc, Vdop, fs, k_start=ks, vel_src=HYBRID_VEL_SRC, vel=dict(Vdop=Vdop))
    if al is None:
        return dict(failed="align_yaw returned None", branch=branch, static_ok=bool(ok))
    sd_deg = float(np.degrees(al["sd"])); t_start = float(tt[al["kb"]] - tt[0])
    from .ekf import Rz
    return dict(accepted=bool(sd_deg <= HYBRID_GATE_SD_DEG and t_start <= HYBRID_GATE_TSTART_S), R_est=Rz(al["psi"]) @ al["R_tb"], psi=float(al["psi"]),
                sd_deg=sd_deg, t_start=t_start, branch=branch, static_ok=bool(ok), ks=int(ks), nmov=int(al["nmov"]))
