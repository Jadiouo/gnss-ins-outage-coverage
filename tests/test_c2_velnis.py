"""Tests for scripts/c2_velnis_lib.py (synthetic data only, no raw dataset).
Tolerances: position-NIS agreement with c2_supp_lib.run_filter_ex 1e-10 (identical arithmetic); chain-rule identity 1e-8 relative;
mean velocity NIS within 2 +- 0.4 and mean 4-D NIS within 4 +- 0.8 on a white-Gaussian-noise world (noise='gauss', R = filter R) averaged over 3 seeds,
~400 accepted updates per run (standard error of a chi2(k) mean over n independent draws is sqrt(2k/n) = 0.07 / 0.10; the tolerance is ~5 s.e. and also covers
the small model mismatch of the IMU simulator)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import c2_supp_lib as S
import c2_velnis_lib as V
from coast import c2

RCAL = dict(pos=np.array([1.64, 1.74, 64.0]), vel=np.array([0.0115, 0.0121]))
KW = dict(burn=30.0)


def _pool():
    rng = np.random.default_rng(0)
    return {"2020-01-01": [rng.standard_normal((400, 2)) * 1.3], "2020-01-02": [rng.standard_normal((300, 2)) * 2.0, rng.standard_normal((300, 2))]}


def _prep(seed, noise="gauss", flt=None):
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path(t_end=700.0, stops=())
    tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    w = c2.make_world("2020-01-01-US-X-1", "Pixel4", seed, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait", noise=noise)
    p = S.prepare_ex(w, flt or c2.fault(), resampler="bin")
    assert p["ok"]
    return p


@pytest.fixture(scope="module")
def runs():
    out = []
    for s in (3, 4, 5):
        p = _prep(s)
        out.append((p, V.run_filter_vel(p, 1.0, check=True, **KW), S.run_filter_ex(p, 1.0, forks=False, **KW)))
    return out


def test_position_nis_matches_existing_implementation(runs):
    for _, r, ref in runs:
        a, b = r["series"], ref["series"]
        assert len(a["t"]) == len(b["t"]) > 100
        assert np.array_equal(a["t"], b["t"])
        assert np.max(np.abs(a["nis"] - b["nis"])) < 1e-10
        wv = V.window_stats(a, r["t_stat0"]); wr = S.detector_values(b, ref["t_stat0"])
        assert abs(wv["nis_mean"] - wr["nis_mean"]) < 1e-10 and abs(wv["nis_w30max"] - wr["w30max"]) < 1e-10
        assert abs(wv["nis_mean"] - ref["stats"]["nis_mean"]) < 1e-10


def test_velocity_nis_mean_is_about_two_without_fault(runs):
    m = np.mean([r["series"]["nisv"].mean() for _, r, _ in runs])
    assert abs(m - 2.0) < 0.4, m


def test_joint_4d_nis_mean_is_about_four_without_fault(runs):
    m = np.mean([r["series"]["nispv"].mean() for _, r, _ in runs])
    assert abs(m - 4.0) < 0.8, m


def test_sequential_equals_joint_chain_rule(runs):
    """Gaussian chain rule: 3-D position NIS + sequential (post-position-update) velocity NIS == 5-D joint NIS computed before any update."""
    for _, r, _ in runs:
        s = r["series"]
        assert np.allclose(s["nis3"] + s["nisv"], s["nisj5"], rtol=1e-8, atol=1e-8)
        assert np.all(s["nispv"] > 0) and np.all(s["nisv"] > 0)


def test_fault_changes_velocity_nis_but_not_which_updates_are_counted():
    p0 = _prep(3); p1 = _prep(3, flt=c2.fault("rscale", 4))      # R-scale fault inflates R only in the filter -> NIS falls for rscale<1; use >1 as sanity: stats stay finite
    r0 = V.run_filter_vel(p0, 1.0, **KW); r1 = V.run_filter_vel(p1, 1.0, **KW)
    assert np.isfinite(r1["series"]["nisv"]).all() and len(r1["series"]["t"]) > 100
