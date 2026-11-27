"""Outage injection + coverage (G0 synthetic gate).  Synthetic IMU from the SPAN-spline trajectory -> initialise (find_static, align_yaw)
-> aided EKF -> at each fork, propagate the IMU alone for T_out s (GNSS outage) and record horizontal error / NEES at each integer second.
Behaviour is that of research/phase3/stage3/plan/white3/gate3.py::run3 (the post-retraction pipeline)."""
import numpy as np
from scipy.stats import chi2

from .delay import est_delay, est_fix_latency
from .ekf import EKF, Rz, resample
from .initialize import align_yaw, find_static, gravity_align, yaw_error_deg
from .synth import FS_HI, load_truth, synth_imu, traj
from .wls import gm_noise, pick_velocity

C95 = chi2.ppf(.95, 2)          # 95 % bound for 2-D NEES
REPORT_TS = (1, 2, 5, 10, 20, 30, 45, 60)


def coverage(forks, T):
    """Fraction of forks whose 2-D NEES at T seconds is within the 95 % chi2(2) bound (None if no fork)."""
    v = [f["rec"][T][1] <= C95 for f in forks if T in f["rec"]]
    return float(np.mean(v)) if v else None


def run_trace(drv=None, ph=None, seed=0, *, truth=None, ba0sd=0.05, bg0sd=3e-3, p0_bg=np.radians(0.5), p0_ba=0.1, init="gvel", init_sd=15.0,
              qm=1.0, qf=1.0, earth=False, g_sim=9.79, tstart=150, burn=120.0, every=45, T_out=60, fs=50.0,
              sig_p=3.0, sig_pz=8.0, sig_v=0.3, lam=1.0, mount="portrait", ssim=1.0, rf=1.0, lag_inj=0.0, lag_mode="none",
              lever=(0.0, 0.0), align_kw=None, tend=None, store_inn=False, gnss_lat=0.0, glat_mode="none", yaw_inj=0.0,
              vel_src=None, sig_vd=0.12, vd_tau=2.0, static_kw=None):
    """One synthetic run.  Either (drv, ph) of a real trace (truth = SPAN spline) or an explicit `truth` dict (tests).
    lag_inj : IMU stamped late by lag_inj s (d_imu).  gnss_lat : GNSS content = truth(t - gnss_lat) (d_g).
    lag_mode / glat_mode : 'none' | 'est' | 'true'  (how each delay is compensated).
    vel_src : velocity source of the DELAY / INITIALISATION estimators (est_delay, find_static, align_yaw); the filter's own velocity
              update keeps the legacy Vm.  None = legacy (white-noise truth velocity, G0 numbers unchanged);
              'doppler' = truth velocity + Gauss-Markov error (sig_vd, vd_tau; measured Doppler-vs-truth: ~0.12 m/s, ~2 s);
              'posdiff' = central difference of the noisy 1 Hz positions Pc; 'truth' = noise-free GNSS-content velocity.
    static_kw : extra find_static kwargs (a_thr, g_thr, v_thr, ...), default none.
    Returns dict(forks, nis, info, nis_t, nis_all)."""
    if init != "gvel":
        raise ValueError(init)
    if fs != 50.0:
        raise ValueError("fork records are taken every 50 samples: fs must be 50 Hz")
    tr = dict(truth) if truth is not None else load_truth(drv, ph, lam)
    if tend:
        tr["t1"] = tr["t0"] + tend
    A, G, tru = synth_imu(tr, seed, qm, g_sim, earth, mount, ba0sd=ba0sd, bg0sd=bg0sd)
    A = A.copy(); G = G.copy(); A[:, 0] += lag_inj * 1e3; G[:, 0] += lag_inj * 1e3        # IMU stamped late by lag_inj
    rng = np.random.default_rng(seed + 10_000)
    t_lo = tr["t0"] + 10; t_hi = tr["t1"] - 1
    Tc = np.arange(np.ceil(t_lo), np.floor(t_hi), 1.0); pc, vc, _ = traj(tr, Tc - gnss_lat)    # GNSS content is truth(t-gnss_lat)
    Pc = pc + rng.standard_normal(pc.shape) * np.array([sig_p, sig_p, sig_pz]) * ssim; Vc = vc[:, :2] + rng.standard_normal((len(Tc), 2)) * sig_v * ssim
    Vm = Vc   # noisy GNSS velocity used by the filter and (legacy) by the delay / yaw estimators
    Ve = Vm   # velocity handed to the estimators
    if vel_src is not None:
        if vel_src == "doppler":
            Ve = vc[:, :2] + gm_noise(len(Tc), sig_vd, vd_tau, np.random.default_rng(seed + 20_000))      # separate stream: legacy draws untouched
        elif vel_src == "truth":
            Ve = vc[:, :2]
        Ve = pick_velocity(vel_src, Tc, Vm, P=Pc, Vdop=Ve, Vtruth=Ve)
    # --- d_g: GNSS fix latency; d_imu: IMU clock offset
    dg = 0.0
    if glat_mode == "est":
        dg = est_fix_latency(Tc, Pc, tr)
    elif glat_mode == "true":
        dg = gnss_lat
    Tc = Tc - dg
    dh, pk = 0.0, 1.0
    if lag_mode == "est":
        dh, pk, _, _ = est_delay(A, G, Tc, Ve)
        if dh is None:
            dh, pk = 0.0, 0.0
    elif lag_mode == "true":
        dh = lag_inj
    A[:, 0] -= dh * 1e3; G[:, 0] -= dh * 1e3
    tt, Ai, Gi = resample(A, G, fs)
    qa0, qg0, qba0, qbg0 = 3e-2 * qf, 1.5e-3 * qf, 2e-3 * qf, 2e-5 * qf
    P0 = np.zeros((15, 15)); P0[0:3, 0:3] = np.eye(3) * 100; P0[3:6, 3:6] = np.eye(3) * 4
    P0[6:8, 6:8] = np.eye(2) * np.radians(2) ** 2; P0[8, 8] = np.radians(180) ** 2
    P0[9:12, 9:12] = np.eye(3) * p0_ba ** 2; P0[12:15, 12:15] = np.eye(3) * p0_bg ** 2
    ks, okk = find_static(tt, Ai, Gi, Tc, Ve, fs, **(static_kw or {})); w = int(5 * fs)
    fm = Ai[ks - w:ks].mean(0)
    R0 = gravity_align(fm); bg0 = Gi[ks - w:ks].mean(0)
    info = {"static_ok": bool(okk), "k_static_s": float(tt[ks] - tt[0])}
    al = align_yaw(tt, Ai, Gi, R0, bg0, Tc, Ve, fs, k_start=ks, **(align_kw or {}))
    kb = al["kb"]; Rb = Rz(al["psi"] + np.radians(yaw_inj)) @ al["R_tb"]; ib = al["ci"]
    P0[8, 8] = np.radians(init_sd) ** 2; P0[0:3, 0:3] = np.eye(3) * 100; P0[3:6, 3:6] = np.eye(3) * 1.0
    f = EKF(Rb, Pc[ib].copy() * [1, 1, 0], np.r_[Vm[ib], 0.0], qa0, qg0, qba0, qbg0, P0); f.bg = bg0.copy()
    info.update(align_sd=float(np.degrees(al["sd"])), align_nmov=al["nmov"])
    it0 = int(np.argmin(abs(tru["t"] - (tt[kb] - 0.0)))); Rt = Rz(tru["th"][it0]) @ tru["Rm"]
    info["yaw_err0"] = yaw_error_deg(Rt, f.R)
    info["t_start"] = float(tt[kb] - tt[0]); info["glat_est"] = dg; info["lag_est"] = dh; info["lag_pk"] = pk
    Hp = np.zeros((3, 15)); Hp[:, 0:3] = np.eye(3); Hv = np.zeros((2, 15)); Hv[:, 3:5] = np.eye(2)
    Rp = np.diag([sig_p ** 2, sig_p ** 2, sig_pz ** 2]) * rf ** 2; Rv = np.eye(2) * (sig_v * rf) ** 2
    ci = ib + 1; forks = []; next_fork = max(tt[0] + tstart, tt[kb] + burn); nis = []; nis_t = []
    lx = np.array([lever[0], lever[1], 0.0])
    for k in range(kb + 1, len(tt)):
        f.prop(Ai[k], Gi[k], 1 / fs); t = tt[k]
        while ci < len(Tc) and Tc[ci] <= t:
            z = Pc[ci] - f.p; S = Hp @ f.P @ Hp.T + Rp; nis.append(float(z[:2] @ np.linalg.solve(S[:2, :2], z[:2]))); nis_t.append(t - tt[0])
            f.update(z, Hp, Rp); f.update(Vm[ci] - f.v[:2], Hv, Rv); ci += 1
        if t >= next_fork and t + T_out < tt[-1] - 1:
            next_fork = t + every
            pk_, vk, _ = traj(tr, np.array([t]))
            if np.hypot(*vk[0, :2]) < 3:
                continue
            g = f.copy(); n = int(T_out * fs); rec = {}
            i_ = int(np.argmin(abs(tru["t"] - t))); Rt = Rz(tru["th"][i_]) @ tru["Rm"]
            yaw_e = yaw_error_deg(Rt, f.R)
            e0 = float(np.linalg.norm(pk_[0, :2] - f.p[:2]))
            tn = t + np.arange(1, n + 1) / fs; pn, _, _ = traj(tr, tn)
            ths = tru["th"][np.clip(np.round((tn - tru["t"][0]) * FS_HI).astype(int), 0, len(tru["th"]) - 1)]
            off = np.c_[np.cos(ths) * lx[0] - np.sin(ths) * lx[1], np.sin(ths) * lx[0] + np.cos(ths) * lx[1]]
            for j in range(1, n + 1):
                g.prop(Ai[k + j], Gi[k + j], 1 / fs)
                if j % 50 == 0:
                    et = pn[j - 1, :2] + off[j - 1] - g.p[:2]
                    rec[j // 50] = (float(np.linalg.norm(et)), float(et @ np.linalg.solve(g.P[0:2, 0:2], et)))
            forks.append(dict(t=float(t - tt[0]), tsince=float(t - tt[kb]), e0=e0, rec=rec, yaw_err=yaw_e,
                              yaw_sd=float(np.degrees(np.sqrt(f.P[8, 8]))), spd=float(np.hypot(*vk[0, :2]))))
    return dict(forks=forks, nis=float(np.mean(nis)) if nis else None, info=info, nis_t=nis_t, nis_all=nis if store_inn else None)


run3 = run_trace   # name used in the research code
