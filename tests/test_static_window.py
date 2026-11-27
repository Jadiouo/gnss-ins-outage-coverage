"""PLAN s0.2 / s0.6: find_static = LAST stationary window before sustained motion (not the first 10 s)."""
import numpy as np

from coast.initialize import find_static

FS = 50.0


def make(n_s=200, shake=(0, 12), move_at=60.0, gnss_still_until=None, imu_quiet=True, seed=0):
    rng = np.random.default_rng(seed)
    tt = 1000 + np.arange(int(n_s * FS)) / FS
    Ai = np.tile([0.0, 0.0, 9.79], (len(tt), 1)) + 0.02 * rng.standard_normal((len(tt), 3))
    Gi = 0.002 * rng.standard_normal((len(tt), 3))
    if imu_quiet:
        a, b = int(shake[0] * FS), int(shake[1] * FS)
        Ai[a:b] += 1.0 * rng.standard_normal((b - a, 3)); Gi[a:b] += 0.08 * rng.standard_normal((b - a, 3))
    m = int(move_at * FS)
    Ai[m:] += 1.0 * rng.standard_normal((len(tt) - m, 3)); Gi[m:] += 0.1 * rng.standard_normal((len(tt) - m, 3))
    Tc = np.arange(1000 + 1, 1000 + n_s - 1, 1.0)
    sp = np.where(Tc - 1000 < (gnss_still_until or move_at), 0.0, 6.0)
    Vm = np.c_[sp, np.zeros_like(sp)]
    return tt, Ai, Gi, Tc, Vm


def test_picks_last_still_window_before_motion_not_first_10s():
    tt, Ai, Gi, Tc, Vm = make()
    k, ok = find_static(tt, Ai, Gi, Tc, Vm, FS)
    t = tt[k] - tt[0]
    assert ok
    assert 55.0 <= t <= 60.5           # the last window ends right before motion at 60 s
    assert t - 5.0 >= 12.0             # window fully after the shaken start (first 12 s were NOT stationary)


def test_gnss_speed_vetoes_quiet_imu():
    """IMU looks quiet but GNSS says moving (phone on a smooth ride): not a stationary window."""
    tt, Ai, Gi, Tc, Vm = make(move_at=100.0, gnss_still_until=40.0)
    k, ok = find_static(tt, Ai, Gi, Tc, Vm, FS)
    assert ok and (tt[k] - tt[0]) <= 41.0


def test_no_static_window_is_flagged():
    tt, Ai, Gi, Tc, Vm = make(shake=(0, 60), move_at=60.0)
    k, ok = find_static(tt, Ai, Gi, Tc, Vm, FS)
    assert not ok                       # falls back to the min-score window, flagged
    assert 0 < k < len(tt)
