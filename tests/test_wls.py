import numpy as np

from coast.wls import acf, ecef2lla, efold_time, gm_noise, resid_stats, wls_error_model


def test_ecef2lla_known_points():
    la, lo, h = ecef2lla(6378137.0, 0.0, 0.0)
    assert abs(la) < 1e-9 and abs(lo) < 1e-9 and abs(h) < 1e-6
    # point 100 m above the equator at 90 E and the north pole (b = a(1-f))
    la, lo, h = ecef2lla(0.0, 6378237.0, 0.0)
    assert abs(lo - 90) < 1e-9 and abs(h - 100) < 1e-5
    b = 6378137.0 * (1 - 1 / 298.257223563)
    la, lo, h = ecef2lla(0.0, 0.0, b)
    assert abs(la - 90) < 1e-6 and abs(h) < 1e-4


def test_gm_noise_recovers_sd_and_acf():
    x = gm_noise(40000, 2.0, 3.0, np.random.default_rng(0))
    assert abs(x.std() - 2.0) < 0.06
    a = acf(x[:, 0], (1, 5))
    assert abs(a[0] - np.exp(-1 / 3)) < 0.03 and abs(a[1] - np.exp(-5 / 3)) < 0.05
    assert abs(efold_time(a[0]) - 3.0) < 0.4


def test_resid_stats_and_model():
    e = gm_noise(5000, 1.0, 2.0, np.random.default_rng(1))
    s = resid_stats(e)
    assert 0.9 < s["sd_e"] < 1.1 and abs(s["ex_kurt"]) < 0.5 and s["acf1"] > 0.5
    sd, a = wls_error_model([e])
    assert abs(sd - 1.0) < 0.1 and a[0] == 1.0 and a[1] > 0.5
