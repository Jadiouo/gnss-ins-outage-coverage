"""PLAN s0.6: heading handling while stopped (velocity direction is undefined at v=0)."""
import numpy as np

from coast.synth import FS_HI, heading, traj


def test_heading_held_through_stop(path, truth):
    t = np.arange(1000 + 200, 1000 + 330, 1 / FS_HI)           # covers the 250-275 s stop
    _, v, _ = traj(truth, t)
    th, thd = heading(v, FS_HI)
    assert np.isfinite(th).all() and np.isfinite(thd).all()
    sp = np.hypot(v[:, 0], v[:, 1])
    stopped = sp < 0.3
    assert stopped.sum() > FS_HI * 5
    # while stopped, heading is held (no rotation from atan2 noise at v~0)
    th_stop = th[stopped]
    assert np.ptp(th_stop) < np.radians(5)
    assert np.abs(thd[stopped]).max() < 0.15
    # no jump anywhere: yaw rate stays at human-driving scale
    assert np.abs(thd).max() < 0.5


def test_heading_fully_stationary_trace_does_not_crash():
    v = np.zeros((4000, 3)) + 1e-3 * np.random.default_rng(0).standard_normal((4000, 3))
    th, thd = heading(v, FS_HI)
    assert (th == 0).all() and (thd == 0).all()


def test_heading_matches_velocity_direction_when_moving(path, truth):
    t = np.arange(1000 + 120, 1000 + 200, 1 / FS_HI)
    _, v, _ = traj(truth, t)
    th, _ = heading(v, FS_HI)
    ref = np.arctan2(v[:, 1], v[:, 0])
    d = np.angle(np.exp(1j * (th - ref)))
    assert np.abs(d[int(FS_HI):-int(FS_HI)]).max() < np.radians(5)      # 0.5 s smoothing only
