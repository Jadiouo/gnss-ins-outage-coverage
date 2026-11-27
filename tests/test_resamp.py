import ast
import pathlib

import numpy as np

from coast.ekf import resample
from coast.resamp import resample_integral

ROOT = pathlib.Path(__file__).resolve().parents[1]


def irregular_stamps(T=120.0, seed=0, p_gap=0.01):
    """~51.6 Hz stamps: 19/20 ms intervals alternating (pattern 19,20,20,19,20,...), plus occasional lost samples (empty 50 Hz bins)."""
    rng = np.random.default_rng(seed)
    dt = np.where(np.arange(int(T * 60)) % 31 < 19, 0.019, 0.020).astype(float)
    t = np.cumsum(dt)
    t = t[t < T]
    keep = rng.random(len(t)) > p_gap
    drop = np.where(~keep)[0]
    for i in drop:                                        # make some real multi-sample holes (2 consecutive lost)
        if i + 1 < len(keep):
            keep[i + 1] = False
    return t[keep]


def rows(t, f):
    return np.c_[t * 1e3, f(t)]


def int_err(tt, Gi, truth_angle_fn, w=30.0, fs=50.0):
    """Max |windowed integrated-rate error| over 30 s windows (rad), integrating the 50 Hz series (sum * 1/fs) from the grid start."""
    th = np.cumsum(Gi, axis=0) / fs
    n = int(w * fs)
    errs = []
    for k in range(0, len(tt) - n, n):
        est = th[k + n - 1] - th[k]
        tru = truth_angle_fn(tt[k + n - 1] + 0.5 / fs) - truth_angle_fn(tt[k] + 0.5 / fs)
        errs.append(np.linalg.norm(est - tru))
    return float(np.sqrt(np.mean(np.square(errs))))


def raw_angle_fn(G):
    """Cumulative trapezoid angle of the raw time-stamped samples (the quantity the filter should integrate), as a function of time."""
    t = G[:, 0] / 1e3
    th = np.vstack([np.zeros(3), np.cumsum(0.5 * (G[1:, 1:] + G[:-1, 1:]) * np.diff(t)[:, None], 0)])
    return lambda x: np.stack([np.interp(x, t, th[:, j]) for j in range(3)], -1)


def test_irregular_const_rate_with_noise_matches_raw_integral():
    """Constant true rate + white noise: the exact resampler reproduces the integral of the raw samples; the bin average drops/duplicates samples (0/1/2 per bin)."""
    t = irregular_stamps(seed=3)
    rng = np.random.default_rng(5)
    G = rows(t, lambda t: np.c_[0.3 + 0 * t, -0.2 + 0 * t, 0.05 + 0 * t]); G[:, 1:] += rng.normal(0, 0.05, (len(t), 3))
    A = rows(t, lambda t: np.zeros((len(t), 3)))
    tt, _, Gold = resample(A, G, 50.0); _, _, Gnew = resample_integral(A, G, 50.0)
    f = raw_angle_fn(G)
    e_old = int_err(tt, Gold, f); e_new = int_err(tt, Gnew, f)
    assert e_new < 0.05 * e_old, (e_old, e_new)


def test_irregular_sine_rate_error_much_smaller():
    t = irregular_stamps()
    for rate, theta in ((lambda t: np.c_[0.8 * np.sin(2 * np.pi * 0.2 * t), 0.4 * np.cos(2 * np.pi * 0.13 * t), 0.1 + 0 * t],
                         lambda t: np.c_[-0.8 / (2 * np.pi * 0.2) * np.cos(2 * np.pi * 0.2 * t), 0.4 / (2 * np.pi * 0.13) * np.sin(2 * np.pi * 0.13 * t), 0.1 * t]),):
        G = rows(t, rate); A = rows(t, lambda t: np.zeros((len(t), 3)))
        tt, _, Gold = resample(A, G, 50.0)
        tt2, _, Gnew = resample_integral(A, G, 50.0)
        assert np.array_equal(tt, tt2)
        e_old = int_err(tt, Gold, theta); e_new = int_err(tt, Gnew, theta)
        assert e_new < 0.1 * e_old, (e_old, e_new)


def test_regular_sampling_agrees_with_binned():
    t = np.arange(0, 60, 0.02)                              # exact 50 Hz, stamps on bin boundaries shifted by half a bin
    t = t + 0.01
    f = lambda t: np.c_[np.sin(t), np.cos(0.7 * t), 0.1 * t]
    z = np.r_[0.0, f(np.array([0.0]))[0]]
    A = np.vstack([z, rows(t, f)]); G = np.vstack([z, rows(t, f)])    # extra row at t=0 puts the grid origin at 0, so every later stamp is a bin centre
    tt, Ao, Go = resample(A, G, 50.0)
    _, An, Gn = resample_integral(A, G, 50.0, exact="AG")
    assert np.abs(Go[2:-2] - Gn[2:-2]).max() < 5e-4         # bin mean vs trapezoid of a smooth signal: differ only at O(dt^2 f'')
    t2 = np.arange(0, 60, 0.0025)                           # 400 Hz regular
    G2 = rows(t2, f)
    _, _, Go2 = resample(G2, G2, 50.0); _, _, Gn2 = resample_integral(G2, G2, 50.0)
    assert np.abs(Go2[2:-2] - Gn2[2:-2]).max() < 2e-3        # legacy bin mean is centred ~half a sample early: slope*1.25 ms


def test_default_keeps_accel_binned_and_unsorted_and_gaps_ok():
    t = irregular_stamps(60.0)
    G = rows(t, lambda t: np.c_[0.2 + 0 * t, 0 * t, 0 * t]); A = rows(t, lambda t: np.c_[0 * t, 0 * t, 9.8 + 0 * t])
    rng = np.random.default_rng(1)
    o = rng.permutation(len(G))                              # non-monotonic stamps
    _, Ab, Gb = resample(A, G); _, Ao, Go = resample_integral(A[o], G[o])
    _, Ao2, _ = resample(A[o], G[o])
    assert np.array_equal(Ao, Ao2)                           # exact='G' leaves accel as the legacy resampler
    assert np.isfinite(Go).all() and np.abs(Go[:, 0] - 0.2).max() < 1e-9
    m = (G[:, 0] < 20e3) | (G[:, 0] > 30e3)                  # a 10 s gap: filled with mean rate (constant here)
    _, _, Gg = resample_integral(A, G[m])
    assert np.isfinite(Gg).all() and np.abs(Gg[:, 0] - 0.2).max() < 1e-9
    Gd = np.vstack([G, G[100:105]])                          # duplicate stamps do not blow up
    _, _, Gdd = resample_integral(A, Gd)
    assert np.isfinite(Gdd).all()


def test_legacy_paths_do_not_import_new_resampler():
    for rel in ("src/coast/c2.py", "src/coast/inject.py", "src/coast/synth.py", "src/coast/initialize.py", "src/coast/ekf.py"):
        src = (ROOT / rel).read_text()
        assert "resamp" not in ast.dump(ast.parse(src)).replace("resample", "") , rel
