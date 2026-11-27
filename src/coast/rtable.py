"""Measurement-noise table R (GNSS position / Doppler velocity) per dataset x phone model.
Estimators work on fixed-bin histograms of residuals (only aggregate statistics leave the Kaggle kernel) and are robust (MAD + truncation-corrected trimmed sd).
Reader: `load_R_table(path)` -> RTable; `RTable.lookup(dataset, model, kind)` -> row dict (falls back to the dataset-level row when the model group was merged).
Limitation: residuals are WLS minus ground truth; GT carries its own error, which is NOT removed here (R is an upper bound on the WLS noise)."""
import csv
import math
from dataclasses import dataclass

import numpy as np

# ------------------------------------------------------------------ histogram estimators
def centers(edges):
    e = np.asarray(edges, float)
    return 0.5 * (e[1:] + e[:-1])


def hist_quantile(counts, edges, q):
    """Quantile (linear interpolation inside the bin) of data summarised by `counts` over `edges`."""
    c = np.asarray(counts, float); e = np.asarray(edges, float); tot = c.sum()
    if tot <= 0:
        return float("nan")
    cum = np.cumsum(c); target = q * tot; i = int(np.searchsorted(cum, target, side="left")); i = min(i, len(c) - 1)
    prev = cum[i - 1] if i > 0 else 0.0
    frac = 0.5 if c[i] == 0 else (target - prev) / c[i]
    return float(e[i] + np.clip(frac, 0, 1) * (e[i + 1] - e[i]))


def hist_mad_sd(counts, edges):
    """(median, 1.4826*MAD) from a histogram.  MAD via the histogram of |x - median| built on the same centers."""
    c = np.asarray(counts, float); med = hist_quantile(c, edges, 0.5); ctr = centers(edges); d = np.abs(ctr - med)
    o = np.argsort(d); cd = np.cumsum(c[o]); tot = cd[-1] if len(cd) else 0
    if tot <= 0:
        return float("nan"), float("nan")
    k = int(np.searchsorted(cd, 0.5 * tot)); half = (edges[1] - edges[0]) / 2
    return med, 1.4826 * float(max(d[o][min(k, len(o) - 1)], half * 0.5))


def trunc_factor(k):
    """sd(truncated N(0,1) at +-k) -- divide a truncated sd by this to recover sigma if the core is Gaussian."""
    phi = math.exp(-k * k / 2) / math.sqrt(2 * math.pi); Phi = 0.5 * (1 + math.erf(k / math.sqrt(2)))
    return math.sqrt(1 - 2 * k * phi / (2 * Phi - 1))


def hist_trim_sd(counts, edges, k=4.0):
    """Trimmed sd: sd (about the median) of the mass within +-k*MADsd, divided by the Gaussian truncation factor.  Insensitive to outliers beyond k*MADsd."""
    c = np.asarray(counts, float); med, s = hist_mad_sd(c, edges)
    if not np.isfinite(s) or s <= 0:
        return float("nan")
    ctr = centers(edges); m = np.abs(ctr - med) <= k * s; w = c[m]
    if w.sum() <= 0:
        return float("nan")
    return float(math.sqrt(np.sum(w * (ctr[m] - med) ** 2) / w.sum()) / trunc_factor(k))


def hist_frac_beyond(counts, edges, med, s, k=3.0):
    """Fraction of mass with |x - med| > k*s (bins whose centre lies beyond)."""
    c = np.asarray(counts, float)
    return float(c[np.abs(centers(edges) - med) > k * s].sum() / c.sum()) if c.sum() > 0 and s > 0 else float("nan")


def rms_about_zero(counts, edges):
    c = np.asarray(counts, float)
    return float(math.sqrt(np.sum(c * centers(edges) ** 2) / c.sum())) if c.sum() > 0 else float("nan")


def tau_from_acf(r, lag=1, dt=1.0):
    """Gauss-Markov correlation time from the autocorrelation r at `lag` samples: r = exp(-lag*dt/tau)."""
    return float(-lag * dt / math.log(r)) if 0 < r < 1 else float("nan")


def n_eff(n, r1):
    """Effective independent sample count for AR(1) with lag-1 correlation r1."""
    return float(n * (1 - r1) / (1 + r1)) if -1 < r1 < 1 else float("nan")


# ------------------------------------------------------------------ leave-one-day-out
def loo_days(day_hists, edges, min_train=1):
    """day_hists: {day: counts}. For each day, estimate (median, sd_mad) on all OTHER days pooled and score the held-out day:
    ratio = MADsd(held-out residuals about the training median) / sd_train, and f3 = held-out fraction beyond 3*sd_train.
    Residuals only -- coverage is never touched.  Returns list of dict(day, ratio, f3, sd_train, n)."""
    out = []
    days = sorted(day_hists)
    for d in days:
        rest = [day_hists[x] for x in days if x != d]
        if len(rest) < min_train:
            continue
        tr = np.sum(rest, axis=0); med, s = hist_mad_sd(tr, edges)
        h = np.asarray(day_hists[d], float); ctr = centers(edges)
        _, sh = hist_mad_sd(h, edges)
        # held-out spread about the TRAIN median (includes any day-level bias)
        shifted = np.abs(ctr - med); o = np.argsort(shifted); cd = np.cumsum(h[o]); tot = cd[-1]
        k = int(np.searchsorted(cd, 0.5 * tot)); sho = 1.4826 * float(shifted[o][min(k, len(o) - 1)])
        out.append(dict(day=d, ratio=sho / s if s > 0 else float("nan"), f3=hist_frac_beyond(h, edges, med, s, 3.0), sd_train=s, n=int(h.sum())))
    return out


# ------------------------------------------------------------------ table IO
@dataclass
class RTable:
    rows: list

    def lookup(self, dataset, model, kind="pos", source=None):
        """Row for (dataset, model, kind).  If that model's group was merged into the dataset level the returned row is the dataset-level row
        (row['merged']=='1' tells you).  Raises KeyError if nothing matches."""
        cand = [r for r in self.rows if r["dataset"] == dataset and r["kind"] == kind and (source is None or r["source"] == source)]
        for r in cand:
            if r["model"] == model:
                return r if r["merged"] != "1" else self._dataset_row(cand, dataset, r)
        raise KeyError((dataset, model, kind))

    @staticmethod
    def _dataset_row(cand, dataset, r):
        for x in cand:
            if x["model"] == "ALL" and x["source"] == r["source"]:
                y = dict(x); y["merged"] = "1"; y["requested_model"] = r["model"]; return y
        raise KeyError((dataset, "ALL"))

    def R(self, dataset, model, kind="pos", source=None, robust="sd_trim"):
        """Diagonal covariance (E,N,U or E,N for velocity) in m^2 (m^2/s^2) from the chosen robust sd column."""
        r = self.lookup(dataset, model, kind, source); ax = "enu" if kind == "pos" else "en"
        f = lambda v: float("nan") if v in ("", None) else float(v)   # blank = axis not estimated (e.g. U for the SPAN-referenced dev set)
        return np.array([f(r[f"{robust}_{a}"]) ** 2 for a in ax])


def load_R_table(path):
    with open(path, newline="") as f:
        return RTable(list(csv.DictReader(f)))


def load_R_lodo(path):
    """Leave-one-date-out table (scripts/r_lodo.py): {(dataset, held_date): RTable} -- the rows estimated WITHOUT the held-out date of that dataset."""
    by = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            by.setdefault((r["dataset"], r["held_date"]), []).append(r)
    return {k: RTable(v) for k, v in by.items()}
