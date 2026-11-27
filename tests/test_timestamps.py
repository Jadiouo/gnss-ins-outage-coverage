"""PLAN s0.6: gaps and non-monotonic timestamps; raw-log parsing."""
import numpy as np

from coast import gsdc
from coast.ekf import resample
from coast.synth import truth_from_arrays, traj


def mk(t, f=lambda t: np.c_[np.sin(t), np.cos(t), 9.79 + 0 * t]):
    return np.c_[t * 1e3, f(t)]


def test_parse_gnsslog_uses_calibrated_rows_only(tmp_path):
    txt = ["# header\n",
           "Raw,1,2,3\n",
           "UncalAccel,1589494244845,19637940404074,9,9,9,0,0,0\n",
           "Accel,1589494244845,19637940404074,0.17,10.15,1.05\n",
           "Gyro,1589494244844,19637939874074,-0.003,0.023,-0.08\n",
           "Accel,1589494244840,19637940304074,0.18,10.16,1.06\n",       # goes backwards
           "Accel,bad,line\n"]
    A, G = gsdc.parse_gnsslog(txt)
    assert A.shape == (2, 4) and G.shape == (1, 4)
    assert A[0, 0] == 1589494244845 and A[1, 1] == 0.18 and G[0, 3] == -0.08


def test_parse_gnsslog_without_imu_is_empty_2d():
    A, G = gsdc.parse_gnsslog(["Raw,1\n", "UncalAccel,1,2,3,4,5\n"])
    assert A.shape == (0, 4) and G.shape == (0, 4)


def test_imu_quality_counts_gaps_and_nonmonotonic():
    t = np.r_[np.arange(0, 10, 0.01), np.arange(12, 20, 0.01)]        # 2 s gap
    t[100], t[101] = t[101], t[100]                                    # one swapped pair -> one backwards step
    q = gsdc.imu_quality(mk(t))
    assert q["n_gaps"] == 1 and abs(q["max_gap"] - 2.01) < 0.02
    assert q["n_nonmono"] == 1 and abs(q["dt_med"] - 0.01) < 1e-6


def test_resample_nonmonotonic_equals_sorted():
    t = np.arange(0, 30, 0.005)
    A = mk(t); G = mk(t, lambda t: np.c_[0 * t, 0 * t, np.sin(0.3 * t)])
    rng = np.random.default_rng(1)
    idx = np.arange(len(t)); sw = 7 * rng.choice(len(t) // 7 - 1, 200, replace=False)
    idx[sw], idx[sw + 1] = idx[sw + 1].copy(), idx[sw].copy()          # local swaps = out-of-order stamps
    tt0, a0, g0 = resample(A, G, 50.0)
    tt1, a1, g1 = resample(A[idx], G[idx], 50.0)
    assert np.allclose(tt0, tt1) and np.allclose(a0, a1, atol=1e-9) and np.allclose(g0, g1, atol=1e-9)
    assert np.isfinite(a1).all()


def test_resample_gap_is_interpolated_and_masked():
    t = np.r_[np.arange(0, 10, 0.005), np.arange(12, 20, 0.005)]
    A = mk(t); G = mk(t)
    tt, Ai, Gi = resample(A, G, 50.0)
    assert np.isfinite(Ai).all()
    m = gsdc.gap_mask(tt, A, 0.25)
    assert m[(tt > 10.5) & (tt < 11.5)].all()                          # inside the gap
    assert not m[(tt < 9.5) | (tt > 12.5)].any()                       # outside it
    assert abs(m.sum() / 50.0 - 1.5) < 0.1                             # 2 s gap minus 0.25 s trust margin on each side


def test_truth_spline_survives_nonmonotonic_nmea_stamps():
    T = np.arange(0, 100, 0.1); P = np.c_[T * 5, np.sin(T / 10) * 50, 0 * T]
    T2 = T.copy(); T2[300:303] = T2[297:300]                           # clock steps backwards
    tr = truth_from_arrays(T2, P, 0, 100)
    p, v, _ = traj(tr, np.array([10.0, 50.0]))
    assert np.isfinite(p).all() and abs(v[0, 0] - 5) < 0.5


NMEA = ["$GPRMC,235958.00,A,3722.0000,N,12203.0000,W,10.0,90.0,011220,,,A*00\n",
        "$GPGGA,235959.00,3722.0000,N,12203.0000,W,1,10,1.0,10.0,M,-30.0,M,,*00\n",
        "$GPGGA,000000.00,3722.0001,N,12203.0000,W,1,10,1.0,10.0,M,-30.0,M,,*00\n",      # UTC midnight rollover
        "$GPGGA,000001.00,3722.0002,N,12203.0000,W,0,10,1.0,10.0,M,-30.0,M,,*00\n"]   # fix quality 0: dropped


def test_nmea_date_rollover_and_fix_filter():
    gga, rmc = gsdc.parse_nmea(NMEA)
    assert len(gga) == 2 and len(rmc) == 1
    assert abs((gga[1, 0] - gga[0, 0]) - 1.0) < 1e-6                    # 23:59:59 -> 00:00:00 next day
    assert abs(gga[0, 1] - (37 + 22 / 60)) < 1e-9 and gga[0, 2] < 0 and abs(gga[0, 3] - (-20.0)) < 1e-9
