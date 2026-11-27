"""Two separate delays (PLAN s0.5), both defined so that a positive value means "late":
  d_imu : IMU stamp = true time + d_imu          (estimated mount-free from gyro yaw rate vs GNSS-velocity heading increments)
  d_g   : GNSS fix content = truth(t - d_g)       (estimated against truth; audit-time data-cleaning step only, never a coverage input)
Compensation: IMU stamps -= d_imu ; GNSS epoch times Tc -= d_g."""
import numpy as np
from scipy.ndimage import uniform_filter1d

from .synth import traj
from .wls import pick_velocity


def est_delay(A, G, Tc, Vm=None, lmax=2.5, step=0.05, sp_min=3.0, vel_src=None, vel=None):
    """Estimate d_imu.  Compares IMU yaw-rate increments (gyro . up, up from low-passed accel) with GNSS-velocity heading increments over
    each 1 s epoch pair.  Returns (d_hat, peak_weighted_corr, grid, corr); d_hat None if fewer than 100 usable moving pairs.
    Velocity: Vm as given (vel_src=None, legacy) or chosen by vel_src in {'posdiff','doppler','truth'} with vel=dict(P=, Vdop=, Vtruth=) (see wls.pick_velocity)."""
    Vm = pick_velocity(vel_src, Tc, Vm, **(vel or {}))
    A = A[np.argsort(A[:, 0], kind="stable")]; G = G[np.argsort(G[:, 0], kind="stable")]   # np.interp needs increasing stamps
    ta = A[:, 0] / 1e3; tg = G[:, 0] / 1e3; fs = 1 / np.median(np.diff(tg))
    g = np.c_[[np.interp(tg, ta, A[:, k]) for k in (1, 2, 3)]].T
    gl = uniform_filter1d(g, int(fs * 5) | 1, axis=0); gl /= np.linalg.norm(gl, axis=1, keepdims=True) + 1e-9
    yr = (G[:, 1:4] * gl).sum(1); Y = np.cumsum(yr) / fs
    hd = np.unwrap(np.arctan2(Vm[:, 1], Vm[:, 0])); sp = np.hypot(Vm[:, 0], Vm[:, 1])
    dg = np.diff(hd); w = np.minimum(sp[:-1], sp[1:]); ok = (w > sp_min) & (np.abs(dg) < 0.5)
    k = np.where(ok)[0]
    if len(k) < 100:
        return None, 0.0, None, None
    dgk = dg[k]; wk = w[k] ** 2
    Ls = np.arange(-lmax, lmax + 1e-9, step); C = []
    for L in Ls:
        di = np.interp(Tc[k + 1] + L, tg, Y) - np.interp(Tc[k] + L, tg, Y)
        a = di - np.average(di, weights=wk); b = dgk - np.average(dgk, weights=wk)
        C.append(np.sum(wk * a * b) / np.sqrt(np.sum(wk * a * a) * np.sum(wk * b * b) + 1e-30))
    C = np.array(C); i = int(np.argmax(C)); L = Ls[i]
    if 0 < i < len(C) - 1:
        y0, y1, y2 = C[i - 1], C[i], C[i + 1]; den = y0 - 2 * y1 + y2
        if den < 0:
            L = Ls[i] + 0.5 * step * (y0 - y2) / den
    return float(L), float(C[i]), Ls, C


def est_fix_latency(Tc, Pc, tr, lmax=1.5, step=0.02):
    """d_g with fix content = truth(t - d_g): minimise the (clipped) horizontal residual vs the truth spline."""
    Ls = np.arange(-lmax, lmax + 1e-9, step); cost = []
    for L in Ls:
        p, _, _ = traj(tr, Tc - L); e = Pc[:, :2] - p[:, :2]; e = e - np.median(e, 0)
        cost.append(np.sum(np.minimum(np.sum(e ** 2, 1), 100.0)))
    cost = np.array(cost); i = int(np.argmin(cost)); L = Ls[i]
    if 0 < i < len(cost) - 1:
        y0, y1, y2 = cost[i - 1], cost[i], cost[i + 1]; den = y0 - 2 * y1 + y2
        if den > 0:
            L = Ls[i] + 0.5 * step * (y0 - y2) / den
    return float(L)
