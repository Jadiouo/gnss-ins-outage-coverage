"""POST HOC -- not part of C2 §12 preregistration.  Library for the full-scale 'other detectors' analysis (scripts/c2_detectors*.py).
Pure functions (no raw data needed): Ljung-Box statistic, the full detector set on a run's innovation record, seed-pair thresholds, paired rejection."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import c2_supp_lib as S

LB_LAG = 10                    # fixed Ljung-Box lag h (defined here, post hoc): the first 10 s of 1 Hz GNSS updates
DETS = ("nis_mean", "w30max", "ac1", "lb10", "bias_drift", "bias_chi2")
DET_NAMES = {"nis_mean": "mean NIS (a)", "w30max": "30 s window max NIS (b)", "ac1": "lag-1 autocorr (c)", "lb10": "Ljung-Box Q(10) (d)",
             "bias_drift": "bias 60 s change (e)", "bias_chi2": "bias+P chi2 (f)"}


def ljung_box_q(x, h=LB_LAG):
    """Ljung-Box Q = n(n+2) sum_{k=1..h} r_k^2 / (n-k), r_k the lag-k sample autocorrelation (about the sample mean, denominator = total sum of squares).
    Under a white series Q ~ chi2(h) (mean h).  nan if n <= h+1 or the series is constant."""
    x = np.asarray(x, float); x = x[np.isfinite(x)]; n = len(x)
    if n <= h + 1:
        return float("nan")
    xc = x - x.mean(); d = float(xc @ xc)
    if d <= 0:
        return float("nan")
    r = np.array([xc[:-k] @ xc[k:] for k in range(1, h + 1)]) / d
    return float(n * (n + 2) * np.sum(r ** 2 / (n - np.arange(1, h + 1))))


def lb_innov(ze, zn, h=LB_LAG):
    """Ljung-Box Q of the standardised position innovation, mean of the E and N components."""
    q = [ljung_box_q(z, h) for z in (ze, zn)]
    q = [v for v in q if np.isfinite(v)]
    return float(np.mean(q)) if q else float("nan")


def all_detectors(ser, t0):
    """Six detector statistics over the accepted updates with t >= t0 (window 'init' -> t_stat0, 'bias' -> t_eff0)."""
    v = S.detector_values(ser, t0)
    m = ser["t"] >= t0
    v["lb10"] = lb_innov(ser["ze"][m], ser["zn"][m]) if m.sum() >= 10 else float("nan")
    return {k: v[k] for k in DETS}


def seed_pair_diffs(vals):
    """vals: dict seed -> x for ONE drive.  All ordered pairs (a != b) of x_a - x_b."""
    ks = sorted(k for k, x in vals.items() if np.isfinite(x))
    return np.array([vals[a] - vals[b] for a in ks for b in ks if a != b], float)


def pooled_pair_diffs(by_drive):
    """by_drive: dict drive -> dict seed -> x.  Seed-pair differences within each drive, pooled over drives (C2_DESIGN §12.4)."""
    parts = [seed_pair_diffs(v) for v in by_drive.values()]
    return np.concatenate(parts) if parts else np.array([])


def rejects(x, thr, mode):
    return S.rejects(x, thr, mode)


def boot_ci(dmeans, nboot=2000, seed=0, level=0.95):
    d = np.asarray(dmeans, float); d = d[np.isfinite(d)]
    if len(d) == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    m = d[rng.integers(0, len(d), (nboot, len(d)))].mean(1)
    a = (1 - level) / 2
    return float(np.quantile(m, a)), float(np.quantile(m, 1 - a))
