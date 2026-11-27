"""POST HOC -- not part of C2 §12 preregistration.  Velocity-innovation NIS statistics for the C2 synthetic faults (answers closed-door review item M1:
'is NIS blind only because it uses the horizontal position innovation?').

Own filter loop (a copy of c2_supp_lib.run_filter_ex WITHOUT forks; src/coast and c2_supp_lib are untouched).  Same arithmetic and order of operations, so the
position NIS reproduces the earlier runs; three statistics are added per accepted post-burn-in update (the same accepted set as every earlier C2 detector):

  nis   : 2-D position NIS, z[:2], S[:2,:2]  (the registered statistic, unchanged)
  nisv  : 2-D velocity NIS.  The filter updates SEQUENTIALLY: position (3-D H_p, R_p) first, then velocity.  nisv is computed at the moment the filter
          itself forms the velocity innovation, i.e. AFTER the position update: zv = Vm - v+, Sv = Hv P+ Hv' + Rv, with the post-position-update state and covariance.
  nispv : 4-D joint NIS of (east/north position innovation, velocity innovation), both innovations taken BEFORE the position update, joint covariance
          S = H P- H' + blockdiag(Rp[:2,:2], Rv), H = [Hp[:2]; Hv].
Optional check=True also records nis3 (3-D position NIS) and nisj5 (5-D joint of 3-D position + velocity, pre-update); chain rule => nisj5 == nis3 + nisv exactly.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import c2_supp_lib as S
from coast import c2
from coast.ekf import EKF

STATS = ("nis", "nisv", "nispv")


def _solve_q(z, Sm):
    return float(z @ np.linalg.solve(Sm, z))


def run_filter_vel(prep, rv=1.0, *, gate=True, init_sd=20.0, burn=120.0, p0_bg=np.radians(0.5), p0_ba=0.1, check=False):
    """Aided EKF with the per-update records above.  Returns dict(series, t_stat0, t_eff0, n_rej)."""
    w, flt = prep["w"], prep["flt"]; fs = prep["fs"]; tt, Ai, Gi = prep["tt"], prep["Ai"], prep["Gi"]
    Pc, Vm, Tc, kb, ib = prep["Pc"], prep["Vm"], w.Tc, prep["kb"], prep["ib"]
    tr = w.tr
    qf = float(flt["val"]) if flt["cls"] == "qscale" else 1.0
    qa0, qg0, qba0, qbg0 = 3e-2 * qf, 1.5e-3 * qf, 2e-3 * qf, 2e-5 * qf
    P0 = np.zeros((15, 15)); P0[0:3, 0:3] = np.eye(3) * 100; P0[3:6, 3:6] = np.eye(3) * 1.0
    P0[6:8, 6:8] = np.eye(2) * np.radians(2) ** 2; P0[8, 8] = np.radians(init_sd) ** 2
    P0[9:12, 9:12] = np.eye(3) * p0_ba ** 2; P0[12:15, 12:15] = np.eye(3) * p0_bg ** 2
    f = EKF(prep["Rb"], Pc[ib].copy() * [1, 1, 0], np.r_[Vm[ib], 0.0], qa0, qg0, qba0, qbg0, P0); f.bg = prep["bg0"].copy()
    Hp = np.zeros((3, 15)); Hp[:, 0:3] = np.eye(3); Hv = np.zeros((2, 15)); Hv[:, 3:5] = np.eye(2)
    Rp = np.diag(w.rcal["pos"]) * rv; Rv = np.diag(w.rcal["vel"]) * rv
    Hj = np.vstack([Hp[:2], Hv]); Rj = np.zeros((4, 4)); Rj[:2, :2] = Rp[:2, :2]; Rj[2:, 2:] = Rv
    Hj5 = np.vstack([Hp, Hv]); Rj5 = np.zeros((5, 5)); Rj5[:3, :3] = Rp; Rj5[3:, 3:] = Rv
    ci = ib + 1; nrej = 0; nrej_tot = 0
    keys = ("t", "nis", "nisv", "nispv") + (("nis3", "nisj5") if check else ())
    L = {k: [] for k in keys}
    t_stat0 = tt[kb] + burn; t_eff0 = max(t_stat0, tr["t0"] + c2.BIAS_ONSET + c2.BIAS_RAMP)
    for k in range(kb + 1, len(tt)):
        f.prop(Ai[k], Gi[k], 1 / fs); t = tt[k]
        while ci < len(Tc) and Tc[ci] <= t:
            z = Pc[ci] - f.p; Sm = Hp @ f.P @ Hp.T + Rp; S2 = Sm[:2, :2]; nis = _solve_q(z[:2], S2)
            ok = (nis <= c2.GATE_NIS) or (not gate)
            rec = None
            if ok or nrej >= c2.MAXREJ:
                if ok and t >= t_stat0:
                    zv0 = Vm[ci] - f.v[:2]                                  # velocity innovation BEFORE the position update (joint statistic only)
                    Sj = Hj @ f.P @ Hj.T + Rj; nispv = _solve_q(np.r_[z[:2], zv0], Sj)
                    rec = dict(t=t, nis=nis, nispv=nispv)
                    if check:
                        rec["nis3"] = _solve_q(z, Sm); rec["nisj5"] = _solve_q(np.r_[z, zv0], Hj5 @ f.P @ Hj5.T + Rj5)
                f.update(z, Hp, Rp); nrej = 0
            else:
                nrej += 1; nrej_tot += 1
            zv = Vm[ci] - f.v[:2]                                           # the filter's own velocity innovation: after the position update
            if rec is not None:
                rec["nisv"] = _solve_q(zv, Hv @ f.P @ Hv.T + Rv)
                for kk in keys:
                    L[kk].append(rec[kk])
            f.update(zv, Hv, Rv); ci += 1
    return dict(series={k: np.array(v, float) for k, v in L.items()}, t_stat0=float(t_stat0), t_eff0=float(t_eff0), n_rej=int(nrej_tot))


def window_stats(ser, t0):
    """Per-run mean and 30-s-window maximum (c2_supp_lib.win_nis_max) of nis / nisv / nispv over accepted updates with t >= t0."""
    m = ser["t"] >= t0; out = {}
    for k in STATS:
        x = ser[k][m]
        out[k + "_mean"] = float(x.mean()) if len(x) >= 10 else float("nan")
        out[k + "_w30max"] = S.win_nis_max(ser["t"][m], x) if len(x) >= 10 else float("nan")
    out["n"] = int(m.sum())
    return out
