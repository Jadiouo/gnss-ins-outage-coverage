"""Shared synthetic world for the tests -- no raw dataset needed."""
import numpy as np
import pytest

from coast.synth import truth_from_arrays


def make_path(t_end=420.0, dt=0.1, stops=((250.0, 275.0),), t_static=60.0):
    """ENU path (10 Hz): static for t_static s, accelerate to ~10 m/s, wandering heading, optional full stops.
    Returns T (s, starting at 1000), P (n,3), speed, heading."""
    t = np.arange(0, t_end, dt)
    v = np.clip((t - t_static) / 20.0, 0, 1) * (10 + 2.5 * np.sin(2 * np.pi * t / 37.0))
    for a, b in stops:
        v *= 1 - np.clip(np.minimum((t - a) / 6.0, (b - t) / 6.0), 0, 1)
    w = (0.12 * np.sin(2 * np.pi * t / 53.0) + 0.09 * np.sin(2 * np.pi * t / 19.0)) * (v > 1.0)
    th = np.cumsum(w) * dt + 0.7
    x = np.cumsum(v * np.cos(th)) * dt
    y = np.cumsum(v * np.sin(th)) * dt
    return 1000.0 + t, np.c_[x, y, np.zeros_like(x)], v, th


@pytest.fixture(scope="session")
def path():
    return make_path()


@pytest.fixture()
def truth(path):
    T, P, _, _ = path
    return truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
