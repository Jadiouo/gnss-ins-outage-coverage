"""PLAN s0.5/s0.6: sign conventions of the two delays (d_imu, d_g) -- inject a known delay in the synthetic world, recover it;
and yaw initialisation (never the 180 deg of the retracted pipeline)."""
import numpy as np
import pytest

from coast.delay import est_delay, est_fix_latency
from coast.ekf import resample
from coast.inject import run_trace
from coast.synth import synth_imu, traj

FAST = dict(every=60, T_out=10, burn=60.0, tstart=100)          # few, short forks: tests target initialisation / delays, not coverage


def gnss(truth, seed=0, gnss_lat=0.0, sig_p=3.0, sig_v=0.3):
    rng = np.random.default_rng(seed + 10_000)
    Tc = np.arange(np.ceil(truth["t0"] + 10), np.floor(truth["t1"] - 1), 1.0)
    pc, vc, _ = traj(truth, Tc - gnss_lat)
    return Tc, pc + rng.standard_normal(pc.shape) * [sig_p, sig_p, 8.0], vc[:, :2] + rng.standard_normal((len(Tc), 2)) * sig_v


@pytest.mark.parametrize("d", [+0.8, -0.6, 0.0])
def test_d_imu_sign_and_recovery(truth, d):
    """IMU stamp = true time + d  =>  est_delay returns +d (stamps must be moved EARLIER by d)."""
    A, G, _ = synth_imu(truth, 0, ba0sd=0.05, bg0sd=3e-3)
    A = A.copy(); G = G.copy(); A[:, 0] += d * 1e3; G[:, 0] += d * 1e3
    Tc, Pc, Vm = gnss(truth)
    dh, pk, _, _ = est_delay(A, G, Tc, Vm)
    assert dh is not None and pk > 0.6
    assert abs(dh - d) < 0.1, (dh, d)


@pytest.mark.parametrize("d", [+0.5, -0.4, 0.0])
def test_d_g_sign_and_recovery(truth, d):
    """GNSS fix content = truth(t - d)  =>  est_fix_latency returns +d (epoch times must be moved EARLIER by d)."""
    Tc, Pc, Vm = gnss(truth, gnss_lat=d, sig_p=1.0)
    assert abs(est_fix_latency(Tc, Pc, truth) - d) < 0.1


def test_two_delays_are_independent_in_the_full_pipeline(truth):
    r = run_trace(truth=truth, seed=1, lag_inj=0.5, lag_mode="est", gnss_lat=0.3, glat_mode="est", **FAST)
    assert abs(r["info"]["lag_est"] - 0.5) < 0.12 and abs(r["info"]["glat_est"] - 0.3) < 0.12
    r0 = run_trace(truth=truth, seed=1, **FAST)
    assert r0["info"]["lag_est"] == 0.0 and r0["info"]["glat_est"] == 0.0
    # compensation direction: after estimation the yaw alignment is as good as with no delays injected
    assert abs(r["info"]["yaw_err0"]) < 10.0


@pytest.fixture(scope="module")
def runs(request):
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path()
    tr = lambda: truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    return {s: run_trace(truth=tr(), seed=s, **FAST) for s in range(3)}


def test_yaw_init_within_10deg_all_seeds(runs):
    for s, r in runs.items():
        assert abs(r["info"]["yaw_err0"]) < 10.0, (s, r["info"])      # the retracted pipeline started at 180 deg
        assert r["info"]["static_ok"] and r["info"]["align_sd"] < 10.0
        assert 55.0 < r["info"]["k_static_s"] < 62.0                  # last still window before motion at t=60 s (not the first 10 s)
        assert all(abs(f["yaw_err"]) < 20.0 for f in r["forks"])


def test_yaw_injection_sign_is_reported_back(truth):
    """yaw_inj adds to the estimated heading, so the reported error (truth - estimate) moves by -yaw_inj."""
    base = run_trace(truth=truth, seed=0, **FAST)["info"]["yaw_err0"]
    inj = run_trace(truth=truth, seed=0, yaw_inj=30.0, **FAST)["info"]["yaw_err0"]
    assert abs((inj - base) - (-30.0)) < 0.5


def test_initial_yaw_sigma_is_not_180():
    import inspect
    assert inspect.signature(run_trace).parameters["init_sd"].default <= 20.0     # moderate prior, not the retracted 180 deg


def test_yaw_init_general_mount_catches_transposed_levelling(truth):
    """End-to-end with a general (non-involutory) mount: the full initialisation chain must give a small yaw error.
    A transposed gravity_align fails here (the 'portrait' mount alone cannot see it: R0 == R0^T)."""
    r = run_trace(truth=truth, seed=0, mount="tilted", **FAST)
    assert abs(r["info"]["yaw_err0"]) < 10.0 and r["info"]["align_sd"] < 10.0
