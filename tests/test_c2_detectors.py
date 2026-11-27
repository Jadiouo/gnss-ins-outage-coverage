"""Tests for scripts/c2_detectors_lib.py (synthetic data only): Ljung-Box implementation, seed-pair thresholds, paired rejection, detector set."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import c2_detectors_lib as D
import c2_supp_lib as S


def _lb_naive(x, h):
    x = np.asarray(x, float); n = len(x); m = x.mean(); den = sum((v - m) ** 2 for v in x); q = 0.0
    for k in range(1, h + 1):
        rk = sum((x[t] - m) * (x[t + k] - m) for t in range(n - k)) / den
        q += rk ** 2 / (n - k)
    return n * (n + 2) * q


def test_ljung_box_matches_naive_formula():
    x = np.random.default_rng(3).standard_normal(60)
    assert D.ljung_box_q(x, 10) == pytest.approx(_lb_naive(x, 10), rel=1e-12)
    assert D.ljung_box_q(x, 3) == pytest.approx(_lb_naive(x, 3), rel=1e-12)


def test_ljung_box_known_value():
    # hand check: x = [1,-1,1,-1,1,-1,1,-1], mean 0, den 8; r1 = -7/8, r2 = 6/8 ; h = 2
    x = np.array([1, -1] * 4, float)
    q = 8 * 10 * ((7 / 8) ** 2 / 7 + (6 / 8) ** 2 / 6)
    assert D.ljung_box_q(x, 2) == pytest.approx(q, rel=1e-12)


def test_ljung_box_null_distribution_and_power():
    rng = np.random.default_rng(0)
    q = np.array([D.ljung_box_q(rng.standard_normal(400), 10) for _ in range(600)])
    assert abs(q.mean() - 10) < 0.7                                   # chi2(10) mean
    from scipy import stats
    assert abs(np.mean(q > stats.chi2.ppf(0.95, 10)) - 0.05) < 0.03   # nominal size
    e = rng.standard_normal(400); ar = np.zeros(400)
    for i in range(1, 400):
        ar[i] = 0.5 * ar[i - 1] + e[i]
    assert D.ljung_box_q(ar, 10) > 100                                # strongly rejects a coloured series
    assert D.ljung_box_q(ar, 10) > stats.chi2.ppf(0.999, 10)


def test_ljung_box_invariances_and_edge_cases():
    x = np.random.default_rng(1).standard_normal(100)
    assert D.ljung_box_q(3 * x + 7, 10) == pytest.approx(D.ljung_box_q(x, 10), rel=1e-10)   # location / scale invariant
    assert np.isnan(D.ljung_box_q(np.ones(50), 10))                                           # constant
    assert np.isnan(D.ljung_box_q(x[:10], 10))                                                # too short
    assert D.lb_innov(x, x[::-1].copy()) == pytest.approx(0.5 * (D.ljung_box_q(x, 10) + D.ljung_box_q(x[::-1].copy(), 10)))


def test_seed_pair_diffs_and_pooling():
    d = D.seed_pair_diffs({1: 1.0, 2: 3.0, 3: 6.0})
    assert len(d) == 6 and sorted(d) == [-5, -3, -2, 2, 3, 5]
    assert len(D.seed_pair_diffs({1: 1.0, 2: np.nan, 3: 2.0})) == 2             # non-finite dropped
    p = D.pooled_pair_diffs({"a": {1: 0.0, 2: 1.0}, "b": {1: 5.0, 2: 5.0, 3: 5.0}})
    assert len(p) == 2 + 6 and np.sum(p == 0) == 6                              # pairs only WITHIN a drive (no drive-to-drive differences)
    assert np.all(np.abs(p) <= 1)


def test_pair_threshold_and_paired_rejection():
    rng = np.random.default_rng(5)
    by = {f"d{i}": {s: rng.standard_normal() + 10 * i for s in range(1000, 1012)} for i in range(17)}     # large drive effect must cancel
    diffs = D.pooled_pair_diffs(by)
    assert len(diffs) == 17 * 132
    thr = S.pair_thr(diffs, 0.05)
    assert thr["hi"] == pytest.approx(-thr["lo"], abs=0.25)                       # symmetric by construction (ordered pairs)
    assert 1.5 < thr["hi"] < 3.2                                                  # ~ 1.96 * sqrt(2)
    assert np.mean(np.abs(diffs) > thr["hi"]) == pytest.approx(0.05, abs=0.01)    # 5 % two-sided false alarm on its own pairs
    assert D.rejects(thr["hi"] + 0.01, thr, "two") and D.rejects(thr["lo"] - 0.01, thr, "two") and not D.rejects(0.0, thr, "two")
    assert D.rejects(thr["up"] + 0.01, thr, "up") and not D.rejects(-100.0, thr, "up")
    assert not D.rejects(float("nan"), thr, "two")


def test_all_detectors_on_synthetic_series():
    rng = np.random.default_rng(2); n = 600; t = np.arange(n) * 1.0 + 200
    ze, zn = rng.standard_normal(n), rng.standard_normal(n)
    ser = dict(t=t, nis=ze ** 2 + zn ** 2, ze=ze, zn=zn, ba=np.zeros((n, 3)), bg=np.zeros((n, 3)), chib=np.ones(n))
    v = D.all_detectors(ser, 250.0)
    assert set(v) == set(D.DETS)
    assert 1.5 < v["nis_mean"] < 2.6 and abs(v["ac1"]) < 0.2 and v["lb10"] < 30 and v["bias_chi2"] == pytest.approx(1.0)
    assert v["w30max"] >= v["nis_mean"]
    col = np.convolve(rng.standard_normal(n + 5), np.ones(6) / 6, "valid")[:n] * 3          # coloured innovations: ac1 and Ljung-Box jump
    ser2 = dict(ser, ze=col, zn=col, nis=2 * col ** 2)
    v2 = D.all_detectors(ser2, 250.0)
    assert v2["ac1"] > 0.6 and v2["lb10"] > 5 * v["lb10"]
    assert all(np.isnan(x) for x in D.all_detectors(ser, 1e9).values())                     # empty window -> nan
