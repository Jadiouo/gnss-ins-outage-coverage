"""Integral-preserving resampler for the C3 path (added before the C3 freeze; fixes the Uncal gyro bin-averaging artefact, see C3_CHANGELOG / C3_DESIGN 5.2).
`coast.ekf.resample` is NOT changed (C2, synth/inject and the G0 scripts keep using it)."""
import numpy as np

from .ekf import resample


def integral_resample_stream(X, tt, fs):
    """X rows [t_ms, x, y, z] (any order, may hold duplicate stamps) -> (len(tt), 3) rates on the grid whose bin k spans [tt[k], tt[k]+1/fs).
    Bin value = (Theta(upper edge) - Theta(lower edge)) * fs with Theta the cumulative trapezoid integral of the time-stamped samples, so the integrated
    quantity (angle for a gyro) matches the raw samples exactly whatever the number of samples per bin (0, 1, 2, ...).  A gap is filled with its mean rate (Theta linear
    across it).  Bins whose upper edge lies beyond the last sample fall back to the rate interpolated at the bin centre."""
    o = np.argsort(X[:, 0], kind="stable")
    t = X[o, 0] / 1e3
    Y = X[o, 1:4]
    keep = np.r_[True, np.diff(t) > 0]                       # drop repeated / non-increasing stamps (first one wins)
    t, Y = t[keep], Y[keep]
    edges = np.r_[tt, tt[-1] + 1 / fs]
    th = np.vstack([np.zeros(3), np.cumsum(0.5 * (Y[1:] + Y[:-1]) * np.diff(t)[:, None], 0)])
    out = np.empty((len(tt), 3))
    for j in range(3):
        out[:, j] = np.diff(np.interp(edges, t, th[:, j])) * fs
    bad = (edges[1:] > t[-1]) | (edges[:-1] < t[0])
    if bad.any():
        for j in range(3):
            out[bad, j] = np.interp(tt[bad] + 0.5 / fs, t, Y[:, j])
    return out


def resample_integral(A, G, fs=50.0, exact="G"):
    """Same grid and return layout as `coast.ekf.resample` -> (bin-centre times, Ai, Gi); the streams named in `exact` ('G', 'A' or 'AG') use the integral-preserving
    resampler, the others the legacy bin average.  C3 uses exact='G' (diagnosis: the accelerometer binning has no measurable effect, gyro angle error explains the whole gap)."""
    tc, Ab, Gb = resample(A, G, fs)
    tt = tc - 0.5 / fs
    return tc, (integral_resample_stream(A, tt, fs) if "A" in exact else Ab), (integral_resample_stream(G, tt, fs) if "G" in exact else Gb)
