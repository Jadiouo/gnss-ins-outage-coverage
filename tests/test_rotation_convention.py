"""PLAN s0.6: rotation-matrix convention.  R maps body -> nav.  At rest in a KNOWN attitude the predicted 'up' (R @ f_body) must be within
1 deg of +z; a transposed matrix (the retracted bug) must be caught."""
import numpy as np
import pytest

from coast.ekf import EKF, Rx, Ry, Rz
from coast.initialize import gravity_align, up_error_deg
from coast.synth import MOUNTS, mount_matrix, synth_imu, truth_from_arrays

G = 9.79
ATT = {   # body -> nav attitudes (yaw, mount) ; includes the near-degenerate portrait mount (phone y ~ up)
    "portrait": Rz(0.3) @ MOUNTS["portrait"],
    "tilted": Rz(-2.0) @ MOUNTS["tilted"],
    "flat": Rz(1.1),
    "roll40": Rz(0.2) @ Rx(np.radians(40)),
    "pitch25_roll60": Rz(2.5) @ Ry(np.radians(25)) @ Rx(np.radians(60)),
}


@pytest.mark.parametrize("name", list(ATT))
def test_up_direction_at_rest(name):
    R_true = ATT[name]
    fm = R_true.T @ np.array([0, 0, G])          # specific force in body: R^T (a - g) with a = 0
    R0 = gravity_align(fm)
    assert up_error_deg(R0, fm) < 1.0
    assert np.allclose(R0 @ R0.T, np.eye(3), atol=1e-9) and np.linalg.det(R0) > 0


def test_portrait_levelling_is_an_involution():
    """Finding: for the synthetic 'portrait' mount (phone y ~ up) the levelled R0 equals its own transpose, so a transposition bug is
    INVISIBLE in that one attitude -- the detection tests below therefore use general attitudes (and the 'tilted' mount)."""
    fm = MOUNTS["portrait"].T @ np.array([0, 0, G])
    R0 = gravity_align(fm)
    assert np.allclose(R0, R0.T, atol=1e-9)


@pytest.mark.parametrize("name", [n for n in ATT if n not in ("flat", "portrait")])
def test_transposed_matrix_is_detected(name):
    """Teeth of the check above: the old bug (np.c_ instead of np.vstack = transpose) gives a large 'up' error."""
    fm = ATT[name].T @ np.array([0, 0, G])
    assert up_error_deg(gravity_align(fm).T, fm) > 5.0


@pytest.mark.parametrize("mount", ["portrait", "tilted"])
def test_static_synth_to_alignment(mount):
    """Simulator and initialiser share one convention: static synthetic IMU -> levelled R has up error < 1 deg and the EKF does not drift."""
    T = np.arange(0, 60, 0.1)
    tr = truth_from_arrays(1000 + T, np.c_[np.zeros((len(T), 2)) + 5.0, np.zeros(len(T))] + 0 * T[:, None], 1000, 1060, np.radians(37))
    A, Gy, _ = synth_imu(tr, 0, qm=0.0, mount=mount, ba0sd=0.0, bg0sd=0.0)
    fm = A[:, 1:4].mean(0)
    R0 = gravity_align(fm)
    assert up_error_deg(R0, fm) < 1.0
    f = EKF(R0, np.zeros(3), np.zeros(3), 0, 0, 0, 0, np.eye(15) * 1e-9)
    for k in range(0, 50 * 20):                  # 20 s of static IMU at 50 Hz
        f.prop(A[4 * k, 1:4], Gy[4 * k, 1:4], 0.02)
    assert np.linalg.norm(f.v) < 0.05 and np.linalg.norm(f.p) < 0.5
    if mount == "portrait":
        return                                    # R0 is an involution here (see test above): transposition undetectable
    bad = EKF(R0.T, np.zeros(3), np.zeros(3), 0, 0, 0, 0, np.eye(15) * 1e-9)     # mutated convention
    for k in range(0, 50 * 20):
        bad.prop(A[4 * k, 1:4], Gy[4 * k, 1:4], 0.02)
    assert np.linalg.norm(bad.v) > 1.0


def test_noiseless_dead_reckoning_matches_truth(truth):
    """Full simulator <-> EKF consistency (specific force, gyro sign, R convention): noiseless IMU, true initial state, 20 s dead reckoning."""
    from coast.synth import traj
    A, Gy, tru = synth_imu(truth, 0, qm=0.0, ba0sd=0.0, bg0sd=0.0)
    t = A[:, 0] / 1e3
    k0 = int(np.argmin(abs(t - 1150.0)))
    p, v, _ = traj(truth, t[[k0]])
    R = Rz(tru["th"][k0]) @ tru["Rm"]
    f = EKF(R, p[0], v[0], 0, 0, 0, 0, np.eye(15) * 1e-9)
    for k in range(k0, k0 + 4 * 50 * 20, 4):
        f.prop(A[k, 1:4], Gy[k, 1:4], 0.02)
    p1, _, _ = traj(truth, t[[k0 + 4 * 50 * 20]])
    assert np.linalg.norm(f.p[:2] - p1[0, :2]) < 3.0
    bad = EKF(R.T, p[0], v[0], 0, 0, 0, 0, np.eye(15) * 1e-9)
    for k in range(k0, k0 + 4 * 50 * 20, 4):
        bad.prop(A[k, 1:4], Gy[k, 1:4], 0.02)
    assert np.linalg.norm(bad.p[:2] - p1[0, :2]) > 50.0
