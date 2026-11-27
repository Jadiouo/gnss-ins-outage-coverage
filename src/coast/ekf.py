"""15-state error-state EKF (R maps body -> nav; nav = ENU, z up).  State: p, v, att, ba, bg.
Behaviour identical to research/phase3/stage2/white2/ekf_gsdc.py."""
import numpy as np

G_NOM = 9.79


def enu(lat, lon, alt, o):
    """Local tangent-plane ENU (small-area equirectangular), origin o=(lat_deg, lon_deg, alt)."""
    R = 6378137.0
    return np.c_[(np.radians(lon) - np.radians(o[1])) * R * np.cos(np.radians(o[0])),
                 (np.radians(lat) - np.radians(o[0])) * R, alt - o[2]]


def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def expm_rot(w):
    th = np.linalg.norm(w)
    if th < 1e-9:
        return np.eye(3) + skew(w)
    K = skew(w / th)
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def Rz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def Rx(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def Ry(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def resample(A, G, fs=50.0):
    """Bin-average accel (A) and gyro (G) rows [t_ms,x,y,z] onto a common fs grid.
    Unsorted / non-monotonic input is sorted first; empty bins (gaps) are filled by linear interpolation.
    Returns (bin-centre times in s, Ai, Gi)."""
    t0 = max(A[:, 0].min(), G[:, 0].min()) / 1e3        # min/max, not first/last row: robust to out-of-order stamps
    t1 = min(A[:, 0].max(), G[:, 0].max()) / 1e3
    tt = np.arange(t0, t1, 1 / fs)

    def rs(X):
        t = X[:, 0] / 1e3
        o = np.argsort(t, kind="stable")
        t = t[o]
        Y = X[o, 1:]
        idx = np.floor((t - t0) * fs).astype(int)
        ok = (idx >= 0) & (idx < len(tt))
        out = np.full((len(tt), 3), np.nan)
        c = np.bincount(idx[ok], minlength=len(tt))
        for k in range(3):
            s = np.bincount(idx[ok], Y[ok, k], len(tt))
            out[:, k] = np.where(c > 0, s / np.maximum(c, 1), np.nan)
        for k in range(3):
            m = np.isnan(out[:, k])
            if m.any():
                out[m, k] = np.interp(tt[m], tt[~m], out[~m, k])
        return out

    return tt + 0.5 / fs, rs(A), rs(G)


class EKF:
    def __init__(s, R, p, v, qa, qg, qba, qbg, P0):
        s.R = R.copy(); s.p = p.copy(); s.v = v.copy(); s.ba = np.zeros(3); s.bg = np.zeros(3); s.P = P0.copy()
        s.q = (qa, qg, qba, qbg)

    def copy(s):
        e = EKF.__new__(EKF)
        e.R = s.R.copy(); e.p = s.p.copy(); e.v = s.v.copy(); e.ba = s.ba.copy(); e.bg = s.bg.copy(); e.P = s.P.copy(); e.q = s.q
        return e

    def prop(s, f, w, dt_):
        qa, qg, qba, qbg = s.q
        fh = f - s.ba; wh = w - s.bg
        an = s.R @ fh + np.array([0, 0, -G_NOM])
        F = np.eye(15); F[0:3, 3:6] = np.eye(3) * dt_
        F[3:6, 6:9] = -skew(s.R @ fh) * dt_; F[3:6, 9:12] = -s.R * dt_
        F[6:9, 12:15] = -s.R * dt_
        s.p = s.p + s.v * dt_ + 0.5 * an * dt_ ** 2; s.v = s.v + an * dt_
        s.R = s.R @ expm_rot(wh * dt_)
        Q = np.zeros((15, 15)); Q[3:6, 3:6] = np.eye(3) * qa ** 2 * dt_; Q[6:9, 6:9] = np.eye(3) * qg ** 2 * dt_
        Q[9:12, 9:12] = np.eye(3) * qba ** 2 * dt_; Q[12:15, 12:15] = np.eye(3) * qbg ** 2 * dt_
        s.P = F @ s.P @ F.T + Q

    def update(s, z, H, Rm):
        """z = measurement - prediction"""
        S = H @ s.P @ H.T + Rm
        K = s.P @ H.T @ np.linalg.inv(S)
        dx = K @ z
        I = np.eye(15)
        s.P = (I - K @ H) @ s.P @ (I - K @ H).T + K @ Rm @ K.T
        s.p += dx[0:3]; s.v += dx[3:6]
        s.R = (np.eye(3) + skew(dx[6:9])) @ s.R
        U, _, Vt = np.linalg.svd(s.R)
        s.R = U @ Vt
        s.ba += dx[9:12]; s.bg += dx[12:15]
