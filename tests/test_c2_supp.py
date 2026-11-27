"""Tests for the C2 supplementary exploratory scripts (scripts/c2_supp_lib.py): synthetic data only, no raw dataset."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import c2_supp_lib as L
from coast import c2
from coast.ekf import resample
from coast.resamp import resample_integral

RCAL = dict(pos=np.array([1.64, 1.74, 64.0]), vel=np.array([0.0115, 0.0121]))


def _pool():
    rng = np.random.default_rng(0)
    return {"2020-01-01": [rng.standard_normal((400, 2)) * 1.3], "2020-01-02": [rng.standard_normal((300, 2)) * 2.0, rng.standard_normal((300, 2))]}


def test_irregular_stamps_pattern_and_rate():
    t = L.irregular_stamps(0.0, 200.0, np.random.default_rng(1))
    dt = np.round(np.diff(t) * 1e3, 6)
    assert set(np.unique(dt)) == {19.0, 20.0}                              # only the two observed intervals
    assert 51.0 < 1 / dt.mean() * 1e3 < 52.8                                # ~51.9 Hz (Pixel4 2022 Uncal gyro)
    assert abs((dt == 19).mean() - L.GYRO_P19) < 0.03
    assert np.all(np.diff(t) > 0) and t[-1] < 200.0
    t2 = L.irregular_stamps(0.0, 200.0, np.random.default_rng(1))
    assert np.array_equal(t, t2)                                            # deterministic
    g, e, m = L.stamp_stats(t)
    assert 51 < g < 53 and m > 0.02                                        # on the 50 Hz bin grid some bins hold two samples (empty bins need jitter beyond 19/20 ms)
    ta = L.irregular_stamps(0.0, 200.0, np.random.default_rng(2), L.ACC_DT_MS, 1 - L.ACC_P17)
    assert set(np.unique(np.round(np.diff(ta) * 1e3, 6))) == {16.0, 17.0}


def test_irregularize_preserves_integral_and_removes_binning_artefact():
    t = np.arange(0, 60.0, 1 / 200.0)
    w = 0.3 * np.sin(2 * np.pi * t / 7.0) + 0.1                               # smooth rate, rad/s
    X = np.c_[t * 1e3, w, 0 * w, 0 * w]
    st = L.irregular_stamps(1.0, 59.0, np.random.default_rng(3))
    Y = L.irregularize(X, st)
    assert Y.shape == (len(st), 4) and np.allclose(Y[:, 0], st * 1e3)
    # the samples integrate to the fine-signal angle (cell-weighted sum over the span between the first and last cell edge)
    b = np.r_[st[0] - 0.5 * (st[1] - st[0]), 0.5 * (st[1:] + st[:-1]), st[-1] + 0.5 * (st[-1] - st[-2])]
    ang_raw = float((Y[:, 1] * np.diff(b)).sum())
    Th = np.r_[0.0, np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(t))]
    ang_true = float(np.interp(b[-1], t, Th) - np.interp(b[0], t, Th))
    assert abs(ang_raw - ang_true) < 1e-9
    # constant rate is reproduced exactly
    C = L.irregularize(np.c_[t * 1e3, np.full(len(t), 0.2), 0 * t, 0 * t], st)
    assert np.allclose(C[:, 1], 0.2, atol=1e-9)


def test_integral_vs_bin_on_irregular_ramp():
    # rate ramp sampled at irregular stamps: the integral resampler keeps the angle, the bin average shifts it by double/empty bins
    rng = np.random.default_rng(5)
    st = L.irregular_stamps(0.0, 300.0, rng); fine_t = np.arange(0, 300.0, 1 / 200.0)
    rate = 0.05 * fine_t / 300.0 + 0.2 * np.sin(2 * np.pi * fine_t / 11.0) + rng.standard_normal(len(fine_t)) * 0.02      # ~ARW of the C2 gyro model
    G = L.irregularize(np.c_[fine_t * 1e3, rate, 0 * rate, 0 * rate], st)
    A = G.copy()
    tc, _, Gb = resample(A, G, 50.0); _, _, Gi = resample_integral(A, G, 50.0)
    Th_true = np.interp(tc + 0.01, fine_t, np.cumsum(rate) / 200.0)           # angle of the fine signal at each bin end
    Th_b = np.cumsum(Gb[:, 0]) / 50.0; Th_i = np.cumsum(Gi[:, 0]) / 50.0
    e_b = np.abs(Th_b - Th_true)[200:-200]; e_i = np.abs(Th_i - Th_true)[200:-200]
    assert np.sqrt(np.mean(e_i ** 2)) < 0.8 * np.sqrt(np.mean(e_b ** 2))


def test_make_irregular_replaces_world_imu():
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path(t_end=100.0, stops=())
    tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    w = c2.make_world("2020-01-01-US-X-1", "Pixel4", 3, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait")
    n0 = len(w.G0); g0 = w.G0.copy()
    L.make_irregular(w, 3)
    assert len(w.G0) < n0 // 3 and not np.allclose(np.diff(w.G0[:, 0]), np.diff(w.G0[:, 0])[0])
    assert set(np.unique(np.round(np.diff(w.G0[:, 0]), 6))) == {19.0, 20.0}
    # the mean gyro level survives the re-sampling (same underlying signal)
    assert np.allclose(w.G0[:, 1:].mean(0), g0[:, 1:].mean(0), atol=2e-3)


def test_prepare_ex_bin_matches_c2_and_run_filter_ex_matches():
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path(t_end=420.0, stops=())
    tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    w = c2.make_world("2020-01-01-US-X-1", "Pixel4", 3, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait")
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    p0 = c2.prepare(w, c2.fault()); p1 = L.prepare_ex(w, c2.fault(), resampler="bin")
    assert p0["ok"] and p1["ok"] and np.array_equal(p0["Ai"], p1["Ai"]) and np.array_equal(p0["Gi"], p1["Gi"])
    r0 = c2.run_filter(p0, 1.0, **kw); r1 = L.run_filter_ex(p1, 1.0, **kw)
    assert r0["stats"] == r1["stats"] and r0["stats_win"] == r1["stats_win"]
    assert np.array_equal(np.nan_to_num(r0["fork_arr"]), np.nan_to_num(r1["fork_arr"]))
    assert len(r1["series"]["t"]) == r1["stats"]["n_upd"]
    pi = L.prepare_ex(w, c2.fault(), resampler="integral"); assert pi["ok"]
    d = L.detector_values(r1["series"], r1["t_stat0"]); assert all(k in d for k in ("nis_mean", "w30max", "bias_chi2", "bias_drift", "ac1"))
    assert abs(d["nis_mean"] - r1["stats"]["nis_mean"]) < 1e-12 and d["w30max"] >= d["nis_mean"]


def test_win_nis_max_and_ac1_and_bias_drift():
    t = np.arange(0, 200.0, 1.0); nis = np.full(200, 2.0); nis[100:130] = 6.0
    assert abs(L.win_nis_max(t, nis, 30.0) - 6.0) < 1e-9
    assert np.isnan(L.win_nis_max(t[:20], nis[:20], 30.0))
    rng = np.random.default_rng(0)
    e = rng.standard_normal(4000); ar = np.zeros(4000)
    for i in range(1, 4000):
        ar[i] = 0.6 * ar[i - 1] + e[i]
    tt = np.arange(4000.0)
    assert abs(L.lag1_autocorr(ar, ar, tt) - 0.6) < 0.05 and abs(L.lag1_autocorr(e, e, tt)) < 0.05
    ba = np.zeros((300, 3)); bg = np.zeros((300, 3)); tt = np.arange(300.0)
    assert L.bias_drift_stat(tt, ba, bg, 0.0) == pytest.approx(0.0)
    ba[:, 0] = 2 * c2.Q_BA * np.sqrt(60) * np.sin(2 * np.pi * tt / 600)       # drifting estimate -> clearly > 0
    assert L.bias_drift_stat(tt, ba, bg, 0.0) > 0.05


def test_within_donor_thresholds_are_donor_specific():
    rng = np.random.default_rng(1)
    runs = []
    sd = {"A": 0.2, "B": 1.0}                                                  # donor B is 5x noisier
    for drv in ("d1", "d2", "d3", "d4"):
        off = rng.normal(0, 3)                                                  # drive effect (must be removed by centring)
        for don in ("A", "B"):
            for _ in range(60):
                runs.append((drv, don, off + rng.normal(0, sd[don])))
    dd = L.within_donor_pair_diffs(runs)
    assert set(dd) == {"A", "B"}
    n = 4 * 60
    assert len(dd["A"]) == n * (n - 1)                                          # all ordered pairs of distinct runs of the donor
    tA, tB = L.pair_thr(dd["A"]), L.pair_thr(dd["B"])
    assert tA["hi"] < 0.3 * tB["hi"]                                            # donor A threshold much tighter
    assert tA["hi"] == pytest.approx(1.96 * np.sqrt(2) * 0.2, rel=0.2)
    assert tA["lo"] == pytest.approx(-tA["hi"], rel=0.1)
    pooled = L.pair_thr(np.concatenate([dd["A"], dd["B"]]))
    x = 0.8                                                                     # a Delta that is detectable against A's thresholds only
    assert L.rejects(x, tA, "two") and not L.rejects(x, pooled, "two") and not L.rejects(x, tB, "two")
    # nan runs ignored, single-run donor gives no differences
    dd2 = L.within_donor_pair_diffs([("d1", "A", 1.0), ("d1", "A", float("nan")), ("d2", "B", 2.0)])
    assert len(dd2["A"]) == 0 and len(dd2["B"]) == 0 and np.isnan(L.pair_thr(dd2["A"])["hi"])
