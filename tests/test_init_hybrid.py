"""Locks the FROZEN 2026-10-24 hybrid initialisation rule (coast.initialize.init_hybrid): constants + branch behaviour.
If a constant test fails because you changed a constant on purpose, record it in research/phase3/stage4/PROGRESS.md."""
import numpy as np
import pytest

import coast.initialize as I
from coast.ekf import resample
from coast.synth import synth_imu, traj, truth_from_arrays
from coast.wls import gm_noise

from conftest import make_path


def test_frozen_constants():
    assert (I.HYBRID_STATIC_A_THR, I.HYBRID_STATIC_G_THR, I.HYBRID_STATIC_V_THR, I.HYBRID_STATIC_WIN) == (0.2, 0.03, 0.5, 5.0)
    assert (I.HYBRID_POST_N, I.HYBRID_POST_ONSET, I.HYBRID_TMAX) == (20.0, 1.5, 600.0)
    assert (I.HYBRID_GATE_SD_DEG, I.HYBRID_GATE_TSTART_S) == (10.0, 450.0)
    assert I.HYBRID_VEL_SRC == "doppler"


def _world(t_static, seed=0):
    T, P, _, _ = make_path(t_static=t_static)
    tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    A, G, _ = synth_imu(tr, seed, qm=0.3, mount="tilted", ba0sd=0.05, bg0sd=3e-3)
    tt, Ai, Gi = resample(A, G, 50.0)
    Tc = np.arange(np.ceil(tr["t0"] + 10), np.floor(tr["t1"] - 1), 1.0)
    _, vc, _ = traj(tr, Tc)
    Vd = vc[:, :2] + gm_noise(len(Tc), 0.12, 2.0, np.random.default_rng(seed + 5))
    return tt, Ai, Gi, Tc, Vd


def test_static_branch_when_a_static_window_exists():
    r = I.init_hybrid(*_world(t_static=60.0))
    assert r["branch"] == "static" and r["static_ok"] and r["accepted"]
    assert r["sd_deg"] <= 10.0 and r["t_start"] <= 450.0


def test_post_motion_branch_when_vehicle_moves_from_the_start():
    tt, Ai, Gi, Tc, Vd = _world(t_static=-200.0)
    r = I.init_hybrid(tt, Ai, Gi, Tc, Vd)
    assert r["branch"] == "post" and not r["static_ok"]
    onset = Tc[np.where(np.hypot(*Vd.T) > 1.5)[0][0]]
    assert abs(tt[r["ks"]] - (onset + 20.0)) < 1.0            # levelled 20 s after motion onset


def test_gate_rejects_late_start(monkeypatch):
    args = _world(t_static=60.0)
    assert I.init_hybrid(*args)["accepted"]
    monkeypatch.setattr(I, "HYBRID_GATE_TSTART_S", 1.0)       # only to prove the gate is evaluated; the frozen value is locked above
    assert not I.init_hybrid(*args)["accepted"]


def test_vehicle_never_moves_is_not_silently_accepted_as_good():
    tt, Ai, Gi, Tc, Vd = _world(t_static=60.0)
    Vd = np.zeros_like(Vd)
    r = I.init_hybrid(tt, Ai, Gi, Tc, Vd)
    assert "failed" in r or not r["accepted"]


@pytest.mark.parametrize("t_static", [60.0, -200.0])
def test_identical_to_the_g0bc_audit_rule(t_static):
    """init_hybrid must be bit-identical to the rule that produced the G0c numbers (scripts/g0bc_lib.rule_hybrid + init_yaw, comp none)."""
    import os, sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    L = pytest.importorskip("g0bc_lib", reason="audit library of another study, not part of this snapshot")
    T, P, _, _ = make_path(t_static=t_static)
    tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    A, G, _ = synth_imu(tr, 0, qm=0.3, mount="tilted", ba0sd=0.05, bg0sd=3e-3)
    Tc = np.arange(np.ceil(tr["t0"] + 10), np.floor(tr["t1"] - 1), 1.0)
    _, vc, _ = traj(tr, Tc)
    Vd = vc[:, :2] + gm_noise(len(Tc), 0.12, 2.0, np.random.default_rng(5))
    tt, Ai, Gi = resample(A, G, 50.0)
    a = I.init_hybrid(tt, Ai, Gi, Tc, Vd)
    b = L.init_yaw(A, G, Tc, Vd, comp="none", static_fn=L.rule_hybrid())
    assert a["psi"] == b["psi"] and np.array_equal(a["R_est"], b["R_est"])
