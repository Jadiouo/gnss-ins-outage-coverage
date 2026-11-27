"""Velocity source (posdiff / doppler / truth) in delay + initialisation, on a synthetic world with a KNOWN delay and heading.
(The tests of the real-data audit code that shared this file belong to another study and are not part of this snapshot.)"""

import numpy as np
import pytest

from coast.delay import est_delay                                       # noqa: E402
from coast.inject import run_trace                                      # noqa: E402
from coast.synth import mount_matrix, synth_imu, traj                   # noqa: E402
from coast.wls import gm_noise, pick_velocity, vel_posdiff              # noqa: E402

FAST = dict(every=60, T_out=10, burn=60.0, tstart=100)


def gnss_series(truth, seed=0, sig_p=3.0, sig_vd=0.12):
    rng = np.random.default_rng(seed + 10_000)
    Tc = np.arange(np.ceil(truth["t0"] + 10), np.floor(truth["t1"] - 1), 1.0)
    pc, vc, _ = traj(truth, Tc)
    P = pc + rng.standard_normal(pc.shape) * [sig_p, sig_p, 8.0]
    Vdop = vc[:, :2] + gm_noise(len(Tc), sig_vd, 2.0, np.random.default_rng(seed + 20_000))
    return Tc, P, Vdop, vc[:, :2]


# ------------------------------------------------------------------ helpers
def test_vel_posdiff_exact_on_a_ramp_and_never_nan():
    T = np.arange(0.0, 20.0)
    P = np.c_[2.0 * T, -1.0 * T + 0.5 * T ** 2]
    V = vel_posdiff(T, P)
    assert np.allclose(V[1:-1, 0], 2.0) and np.allclose(V[1:-1, 1], -1.0 + T[1:-1], atol=1e-9)        # central difference is exact for quadratics
    assert np.allclose(V[0], [2.0, -0.5]) and np.isfinite(V).all()
    Tg = np.r_[T[:8], T[14:]]; Pg = np.c_[2.0 * Tg, 0 * Tg]                                            # 6 s gap
    Vg = vel_posdiff(Tg, Pg)
    assert np.isfinite(Vg).all() and np.allclose(Vg[:, 0], 2.0)                                       # one-sided next to the gap, not a 6 s average across it


def test_pick_velocity_contract():
    T = np.arange(5.0); V0 = np.ones((5, 2)); P = np.c_[T, T]
    assert pick_velocity(None, T, V0) is V0                                      # legacy: untouched
    assert np.allclose(pick_velocity("posdiff", T, V0, P=P), 1.0)
    assert np.allclose(pick_velocity("doppler", T, V0, Vdop=2 * V0), 2.0)
    assert np.allclose(pick_velocity("truth", T, V0, Vtruth=3 * V0), 3.0)
    for src, kw in (("posdiff", {}), ("doppler", {}), ("truth", {})):
        with pytest.raises(ValueError):
            pick_velocity(src, T, V0, **kw)
    with pytest.raises(ValueError):
        pick_velocity("rmc", T, V0)


# ------------------------------------------------------------------ d_imu from a Doppler velocity
@pytest.mark.parametrize("d", [+0.8, -0.6, 0.0])
def test_d_imu_recovered_with_doppler_source(truth, d):
    A, G, _ = synth_imu(truth, 0, ba0sd=0.05, bg0sd=3e-3)
    A = A.copy(); G = G.copy(); A[:, 0] += d * 1e3; G[:, 0] += d * 1e3
    Tc, P, Vdop, Vt = gnss_series(truth)
    dh, pk, _, _ = est_delay(A, G, Tc, None, vel_src="doppler", vel=dict(Vdop=Vdop))
    assert dh is not None and pk > 0.6
    assert abs(dh - d) < 0.1, (dh, d)
    # truth source (oracle) is at least as good
    dt_, _, _, _ = est_delay(A, G, Tc, None, vel_src="truth", vel=dict(Vtruth=Vt))
    assert abs(dt_ - d) < 0.1


def test_legacy_default_equals_explicit_vm(truth):
    """vel_src=None must reproduce the old behaviour exactly (G0 numbers unchanged)."""
    A, G, _ = synth_imu(truth, 0, ba0sd=0.05, bg0sd=3e-3)
    Tc, P, Vdop, Vt = gnss_series(truth)
    Vm = Vt + np.random.default_rng(3).standard_normal(Vt.shape) * 0.3
    a = est_delay(A, G, Tc, Vm)
    b = est_delay(A, G, Tc, Vm, vel_src=None, vel=dict(Vdop=Vdop))          # extra data is ignored when vel_src is None
    assert a[0] == b[0] and a[1] == b[1]


def test_run_trace_default_unchanged_and_doppler_recovers(truth):
    base = run_trace(truth=truth, seed=1, **FAST)
    again = run_trace(truth=truth, seed=1, vel_src=None, static_kw=None, **FAST)
    assert base["info"]["yaw_err0"] == again["info"]["yaw_err0"] and base["nis"] == again["nis"]
    r = run_trace(truth=truth, seed=1, lag_inj=0.5, lag_mode="est", vel_src="doppler", **FAST)
    assert abs(r["info"]["lag_est"] - 0.5) < 0.12
    assert abs(r["info"]["yaw_err0"]) < 10.0 and r["info"]["static_ok"]
    # filter-side noise stream is untouched by the doppler draw
    r0 = run_trace(truth=truth, seed=1, vel_src="truth", **FAST)
    assert abs(r0["info"]["yaw_err0"]) < 10.0


def test_static_kw_reaches_find_static(truth):
    ok = run_trace(truth=truth, seed=1, static_kw=dict(a_thr=0.5), **FAST)["info"]
    imp = run_trace(truth=truth, seed=1, static_kw=dict(a_thr=1e-6), **FAST)["info"]       # impossible threshold -> fallback window, ok=False
    assert ok["static_ok"] and not imp["static_ok"]


def test_find_start_post_motion_is_n_seconds_after_onset(truth):
    from coast.ekf import resample
    from coast.initialize import find_start_post_motion
    A, G, _ = synth_imu(truth, 0)
    tt, Ai, Gi = resample(A[::4], G[::4], 50.0)
    Tc, P, Vdop, Vt = gnss_series(truth)
    t_on = Tc[np.where(np.hypot(*Vdop.T) > 1.5)[0][0]]            # first epoch above 1.5 m/s on the supplied velocity
    k = find_start_post_motion(tt, Tc, None, 50.0, N=20.0, vel_src="doppler", vel=dict(Vdop=Vdop))
    assert abs(tt[k] - (t_on + 20.0)) < 0.05 and 55 < t_on - tt[0] < 75
    k2 = find_start_post_motion(tt, Tc, Vdop, 50.0, N=10.0)           # legacy call: Vm given, no vel_src
    assert abs(tt[k2] - (t_on + 10.0)) < 0.05
