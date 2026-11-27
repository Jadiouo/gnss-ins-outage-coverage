"""G0 must see a transposed gravity_align (WHITE W3): with asymmetric mounts the gate ITSELF fails, not only the unit tests.
The mutation is applied in memory to coast.inject (the formal code is not touched); the Kaggle mutation run does the same on a tarball copy."""
import numpy as np
import pytest

from coast import gate, inject
from coast.ekf import Rz
from coast.initialize import gravity_align, yaw_error_deg
from coast.synth import GENERAL_RPY, mount_matrix, resolve_mount, synth_imu

FAST = dict(every=60, T_out=10, burn=60.0, tstart=100)


def test_resolve_mount_reproducible_and_mixed():
    keys = [f"d{i}/Pixel4/{s}" for i in range(6) for s in range(2)]
    a = [resolve_mount("asym", k) for k in keys]
    assert a == [resolve_mount("asym", k) for k in keys]
    assert GENERAL_RPY in a and any(m != GENERAL_RPY for m in a)
    assert resolve_mount("portrait", "x") == "portrait"
    cups = [resolve_mount("cupholder", k) for k in keys]
    assert len({round(c[2], 3) for c in cups}) > 6                                       # arbitrary yaw
    assert all(1.5 <= abs(c[0]) <= 4 and 1.5 <= abs(c[1]) <= 4 for c in cups)            # flat but not exactly level


@pytest.mark.parametrize("m", ["general", "cupholder"])
def test_asym_mount_breaks_involution(m):
    Rm = mount_matrix(resolve_mount(m, "k/1/0")); fm = Rm.T @ np.array([0, 0, 9.79])
    R0 = gravity_align(fm)
    assert not np.allclose(R0, R0.T, atol=1e-2)       # unlike 'portrait', a transposition now changes the result


def _cells(truth, mounts, mutate, monkeypatch):
    if mutate:
        monkeypatch.setattr(inject, "gravity_align", lambda fm: gravity_align(fm).T)    # the original np.c_ bug
    cells = []
    for seed, spec in enumerate(mounts):
        r = inject.run_trace(truth=truth, seed=seed, mount=resolve_mount(spec, f"t/P/{seed}"), **FAST)
        cells.append(dict(drv="t", ph="P", seed=seed, nis=r["nis"], yaw0=r["info"]["yaw_err0"], forks=r["forks"]))
    return cells


MOUNTS = ["general", "cupholder"]


def test_gate_passes_clean_pipeline_on_asym_mounts(truth, monkeypatch):
    cells = _cells(truth, MOUNTS, False, monkeypatch)
    assert max(abs(c["yaw0"]) for c in cells) <= gate.YAW_LIMIT_DEG, [c["yaw0"] for c in cells]


def test_gate_fails_on_transposed_gravity_align(truth, monkeypatch):
    cells = _cells(truth, MOUNTS, True, monkeypatch)
    res, _ = gate.evaluate(cells, init_sd=15.0)
    st = {i: s for i, _, s, _ in res}
    # the detection comes from the 'general' mount (yaw0 ~ 22 deg > 10); the nearly-level 'cupholder' alone is blind to the bug
    # (transposition error ~ tilt^2 and the delta-v yaw alignment absorbs it) -- recorded finding, see PROGRESS.
    assert st[4] == "FAIL", (st, [c["yaw0"] for c in cells])


def test_criterion4_is_preregistered_10deg():
    assert gate.YAW_LIMIT_DEG == 10.0
