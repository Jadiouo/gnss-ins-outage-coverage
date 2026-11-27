import csv

import numpy as np

from coast.rtable import (RTable, hist_frac_beyond, hist_mad_sd, hist_quantile, hist_trim_sd, load_R_table, loo_days, n_eff, rms_about_zero,
                          tau_from_acf, trunc_factor)

EDGES = np.linspace(-30, 30, 601)


def H(x):
    return np.histogram(np.clip(x, -29.99, 29.99), EDGES)[0]


def test_hist_quantile_and_mad_gaussian():
    x = np.random.default_rng(0).normal(0.5, 2.0, 200000)
    c = H(x)
    assert abs(hist_quantile(c, EDGES, 0.5) - 0.5) < 0.05
    med, s = hist_mad_sd(c, EDGES)
    assert abs(med - 0.5) < 0.05 and abs(s - 2.0) < 0.08
    assert abs(hist_trim_sd(c, EDGES) - 2.0) < 0.08


def test_robust_to_gross_outliers():
    rng = np.random.default_rng(1); x = np.r_[rng.normal(0, 1.5, 100000), rng.normal(0, 25, 5000)]   # 5% gross errors
    c = H(x); _, s = hist_mad_sd(c, EDGES)
    assert s < 1.8                                  # sd of the mixture is ~6; MAD stays near the core
    assert hist_trim_sd(c, EDGES) < 1.9
    assert hist_frac_beyond(c, EDGES, 0.0, s, 3.0) > 0.03   # heavy-tail indicator sees them
    assert rms_about_zero(c, EDGES) > 4


def test_trunc_factor_and_tau_neff():
    assert abs(trunc_factor(4.0) - 1.0) < 1e-3 and trunc_factor(1.0) < 0.6
    assert abs(tau_from_acf(np.exp(-1 / 3.6)) - 3.6) < 1e-9 and np.isnan(tau_from_acf(1.2)) and np.isnan(tau_from_acf(-0.1))
    assert abs(tau_from_acf(np.exp(-5 / 2.0), lag=5) - 2.0) < 1e-9
    assert n_eff(1000, 0.0) == 1000 and n_eff(1000, 0.5) < 400


def test_loo_stable_when_homogeneous_and_flags_odd_day():
    rng = np.random.default_rng(2)
    days = {f"d{i}": H(rng.normal(0, 2.0, 20000)) for i in range(5)}
    res = loo_days(days, EDGES)
    assert len(res) == 5 and all(0.9 < r["ratio"] < 1.1 for r in res) and all(r["f3"] < 0.01 for r in res)
    days["bad"] = H(rng.normal(0, 6.0, 20000))      # a day with 3x the noise
    res = {r["day"]: r for r in loo_days(days, EDGES)}
    assert res["bad"]["ratio"] > 2.5 and res["bad"]["f3"] > 0.2 and res["d0"]["ratio"] < 1.1


def test_loo_never_uses_heldout_day():
    rng = np.random.default_rng(3)
    a = H(rng.normal(0, 1, 5000)); b = H(rng.normal(0, 1, 5000)); c = H(rng.normal(0, 1, 5000))
    r1 = {x["day"]: x["sd_train"] for x in loo_days({"a": a, "b": b, "c": c}, EDGES)}
    c2 = H(rng.normal(0, 50, 5000))                 # change day c only: folds a,b change, fold c must not
    r2 = {x["day"]: x["sd_train"] for x in loo_days({"a": a, "b": b, "c": c2}, EDGES)}
    assert r1["c"] == r2["c"] and r1["a"] != r2["a"]


def test_rtable_reader_and_merged_fallback(tmp_path):
    p = tmp_path / "R.csv"
    cols = ["dataset", "model", "level", "source", "kind", "merged", "sd_trim_e", "sd_trim_n", "sd_trim_u"]
    rows = [["conf2023", "ALL", "dataset", "WLS-GT1Hz", "pos", "0", "2", "3", "4"], ["conf2023", "pixel5", "model", "WLS-GT1Hz", "pos", "0", "1", "1.5", "2"],
            ["conf2023", "pixel7", "model", "WLS-GT1Hz", "pos", "1", "2", "3", "4"]]
    with open(p, "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols); w.writerows(rows)
    t = load_R_table(p)
    assert isinstance(t, RTable)
    assert t.lookup("conf2023", "pixel5")["sd_trim_e"] == "1"
    m = t.lookup("conf2023", "pixel7"); assert m["merged"] == "1" and m["model"] == "ALL" and m["requested_model"] == "pixel7"
    assert np.allclose(t.R("conf2023", "pixel5"), [1, 2.25, 4])
    try:
        t.lookup("conf2023", "nope"); assert False
    except KeyError:
        pass


def test_real_table_if_present():
    import os
    import pytest
    p = os.path.join(os.path.dirname(__file__), "..", "runs", "r_est_20261024", "R_table.csv")
    if not os.path.exists(p):
        pytest.skip("R_table.csv not generated")
    t = load_R_table(p)
    r = t.lookup("conf2022", "pixel5"); assert r["merged"] == "0" and float(r["sd_trim_e"]) > 0.5
    m = t.lookup("conf2023", "sm-a226b"); assert m["merged"] == "1" and m["model"] == "ALL"
    assert t.R("conf2022", "mi8", "vel").shape == (2,) and t.R("dev2020", "pixel4", source="WLS-SPAN")[0] > 0
