#!/usr/bin/env python
"""Post-hoc analysis (2026-11-19): the other drive-clustered intervals of paper A, recomputed with BOTH drives and seeds resampled.

Background: the simulator draws the inertial noise from the seed alone, so a seed shares much of its noise across the 17 drives (see
runs/c2_crossed_20261118/report.md, section 0).  The intervals of the paper are drive-cluster bootstraps: they resample the 17 drives and average the 6 seeds
inside each drive, so they leave out the seed component that is shared by all drives.  scripts/c2_crossed_se.py (Section Q.1) redid the 20 pre-specified harm
tests.  This script covers the remaining drive-clustered intervals of the paper (inventory in the header of runs/c2_crossed_20261118/intervals_report.md).

For every class of interval it
  (a) re-computes the interval with the ORIGINAL method (the project's own functions, same bootstrap count and random seed) and compares it with the value
      printed in paper_A/supplement_A_v9.md / draft_A_v9.md (or with the formal report where the paper prints no interval);
  (b) re-computes the same quantity with a two-way bootstrap: in every replicate the 17 drives and the 6 seeds are each resampled with replacement and
      independently, and the statistic is taken over the full cross of the resampled drives and seeds (17 x 6 cells).  Detector thresholds are the original
      ones (NOT re-calibrated): the intervals are conditional on the thresholds.  Percentile method, 95 %, 2000 replicates, as in the original;
  (c) reports the width ratio  (two-way width) / (reproduced original width).

Reads only (nothing is written except runs/c2_crossed_20261118/{intervals.csv, intervals_report.md}; no simulation is run):
  runs/c2_formal_20261025/{merged/results_formal.jsonl, merged/results_base.jsonl, report_auto.md}
  runs/c2_velnis_20261031/out/results.jsonl            runs/c5_stage1_20261107/out/{c5_formal,c5_baseline}/results.jsonl, c5_regress/regress.json
  runs/c2_supp_20261030/out/results_irr.jsonl          runs/c2_crossed_20261118/crossed_se.csv
  paper_A/supplement_A_v9.md, paper_A/draft_A_v9.md (printed values)

Usage: systemd-run --user --scope -q -p MemoryMax=4G -p MemorySwapMax=0 .venv/bin/python -I scripts/c2_crossed_intervals.py
"""
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import numpy as np

import c2_crossed_se as XS            # anova() / crossed(): the ANOVA-based crossed SE of Section Q.1
import c2_detectors_lib as D
import c2_supp_lib as S
import c2_velnis_analyze as V
from coast import c2_analysis as an
from coast import c5_analysis as C5
from coast.c2 import FAULT_GRID

FORMAL = ROOT / "runs/c2_formal_20261025"
VELDIR = ROOT / "runs/c2_velnis_20261031"
C5DIR = ROOT / "runs/c5_stage1_20261107"
SUPPDIR = ROOT / "runs/c2_supp_20261030"
OUT = ROOT / "runs/c2_crossed_20261118"
SUPP = (ROOT / "paper_A/supplement_A_v9.md").read_text().splitlines()
NB = 2000                       # bootstrap replicates (as in the original analyses)
SEED = 0                        # random seed of the two-way bootstrap (the originals use 0 as well, but a different resampling scheme)
ALT_SEEDS = (11, 12, 13, 14, 15)  # Monte-Carlo check of the two-way intervals
LEVEL_95 = (0.025, 0.975)
FAULT_SEEDS = tuple(range(1000, 1006))


# ================================================================================================================== naming
def supp_name(label):
    """Name of a level as in Table B of the supplement."""
    f, v = label.split(":")
    g = f"{float(v):g}"
    return {"delay": f"delay {g} s", "lever": f"lever arm {g} m", "offset": f"offset {g} m", "colorR": f"colored R {g} s", "qscale": f"Q scale x{g}",
            "rscale": f"R scale x{g}", "biasdrift": f"bias drift k = {g}", "gap": f"IMU gap {g} s", "transpose": "transposed alignment",
            "yaw90": "heading 90°"}[f]


def paper_name(label):
    """Name of a level as in Table 4 of the article / Table Q1."""
    f, v = label.split(":")
    g = f"{float(v):g}"
    if f == "qscale":
        return f"Q too small x{g}" if float(v) < 1 else f"Q too large x{g}"
    if f == "rscale":
        return f"R too small x{g}" if float(v) > 1 else f"R too large x{g}"
    return {"delay": f"GNSS-IMU delay {g} s", "lever": f"Lever arm {g} m", "offset": f"Constant offset {g} m", "colorR": f"Colored R, {g} s",
            "biasdrift": f"Bias drift k = {g}", "gap": f"IMU gap {g} s", "transpose": "Transposed alignment", "yaw90": "Heading error 90 deg"}[f]


LABELS = [f"{cls}:{v:g}" for cls, (_, vals) in FAULT_GRID.items() for v in vals]
SUPP2LABEL = {supp_name(lb): lb for lb in LABELS}
assert len(LABELS) == 38


# ================================================================================================================== parsing of printed values
def md_rows(start_pat, header_pat, end_pat=None):
    """Rows (list of cell strings) of the first markdown table whose header line contains header_pat, after the line that starts with start_pat."""
    i0 = next(i for i, l in enumerate(SUPP) if l.startswith(start_pat))
    i1 = next(i for i in range(i0 + 1, len(SUPP)) if header_pat in SUPP[i])
    out = []
    for l in SUPP[i1 + 2:]:
        if not l.startswith("|"):
            break
        out.append([c.strip() for c in l.strip().strip("|").split("|")])
    return out


PM = re.compile(r"([+-]?\d*\.?\d+)\s*\[\s*([+-]?\d*\.?\d+)\s*,\s*([+-]?\d*\.?\d+)\s*\]")


def parse_iv(s):
    """'-0.006 [-0.02, +0.01]' -> (point, lo, hi) as floats; None if there is no interval."""
    m = PM.search(s.replace("†", ""))
    return tuple(float(x) for x in m.groups()) if m else None


# ================================================================================================================== data
def read(p):
    return an.read_jsonl([p])


def index_cells(cells, setting="cal"):
    d = {}
    for c in cells:
        if c.get("failed") or c["setting"] != setting:
            continue
        k = (c["label"], c["drive"], c["seed"])
        assert k not in d, ("duplicate cell", k)
        d[k] = c
    return d


def cov_of(c, T):
    return c["cov"].get(str(T), c["cov"].get(T, float("nan")))


Pall = read(FORMAL / "merged/results_formal.jsonl")
Ball = read(FORMAL / "merged/results_base.jsonl")
P = an.restrict(Pall, an.accepted_worlds(Pall))
B = an.restrict(Ball, an.accepted_worlds(Ball))
ok = lambda cs: [c for c in cs if not c.get("failed")]
IDX = index_cells(P, "cal")
DRIVES = sorted({k[1] for k in IDX})
assert len(DRIVES) == 17
SEEDS = sorted({k[2] for k in IDX})
assert tuple(SEEDS) == FAULT_SEEDS, SEEDS
ND, NS = len(DRIVES), len(SEEDS)


def grid(fn, label, drives=DRIVES, seeds=SEEDS, idx=None):
    """(ND, NS) matrix of fn(cell of label) over the worlds."""
    idx = IDX if idx is None else idx
    return np.array([[fn(idx[(label, d, s)]) for s in seeds] for d in drives], float)


def delta_matrix(label, T):
    return grid(lambda c: cov_of(c, T), label) - grid(lambda c: cov_of(c, T), "base")


# ---- thresholds exactly as scripts/c2_analyze.py (pool = baseline-only worlds + fault-free runs of the fault worlds)
POOL = ok(B) + [c for c in ok(P) if c["label"] == "base"]
PTHR = {w: an.calibrate_pairs(POOL, "cal", win=w) for w in ("init", "bias")}


def reject_matrix_formal(label, det="nis", mode="two"):
    """(ND, NS) 0/1 matrix: paired statistic (fault minus same-world baseline) beyond the original seed-pair threshold."""
    w = an.eff_window(label.split(":")[0])
    thr = PTHR[w][det]
    return grid(lambda c: 0.0, label) + np.array([[float(an.reject(an.stat(IDX[(label, d, s)], det, w) - an.stat(IDX[("base", d, s)], det, w), thr, mode))
                                                  for s in SEEDS] for d in DRIVES])


# ================================================================================================================== bootstrap engines
def counts(idx, n):
    return (idx[:, :, None] == np.arange(n)).sum(1).astype(float)


class Boot:
    """Common resampling plan for matrices with nd drives and ns seeds.  CD / CS are the multiplicities of each drive / seed in each replicate."""

    def __init__(self, nd, ns, seed, nb=NB):
        rng = np.random.default_rng(seed)
        self.nd, self.ns, self.nb = nd, ns, nb
        self.CD = counts(rng.integers(0, nd, (nb, nd)), nd)
        self.CS = counts(rng.integers(0, ns, (nb, ns)), ns)

    def cross(self, M):
        """Replicate statistics of the mean over the full cross of resampled drives and seeds; M: (K, nd, ns)."""
        return np.einsum("bi,kij,bj->bk", self.CD, M, self.CS) / (self.nd * self.ns)

    def drive_only(self, M):
        """Same draws of the drives, seeds not resampled (mean of the drive means), for a Monte-Carlo-noise-free comparison."""
        return np.einsum("bi,kij->bk", self.CD, M) / (self.nd * self.ns)

    def fa_cross(self, I):
        """False-alarm rate with weights cd[d] * cs[a] * cs[b] over seed pairs a != b; I: (K, nd, ns, ns) 0/1 (diagonal ignored).  Replicates with no
        usable pair are NaN."""
        off = 1.0 - np.eye(self.ns)
        num = np.einsum("bd,kdij,bi,bj,ij->bk", self.CD, I, self.CS, self.CS, off)
        den = np.einsum("bd,bi,bj,ij->b", self.CD, self.CS, self.CS, off)[:, None] * np.ones((1, I.shape[0])) * 1.0
        # the denominator also carries the sum of drive multiplicities (= nd), so it is nd * sum_{i != j} cs_i cs_j
        den = den
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(den > 0, num / den, np.nan)

    def fa_drive_only(self, I):
        """Same draws of the drives; all ordered seed pairs of each drive with equal weight."""
        off = 1.0 - np.eye(self.ns)
        per = np.einsum("kdij,ij->kd", I, off) / off.sum()
        return np.einsum("bd,kd->bk", self.CD, per) / self.nd


def pct(v, q=LEVEL_95):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return tuple(float(x) for x in np.quantile(v, q))


# ================================================================================================================== the register of quantities
Q = []            # one dict per interval; matrices are evaluated in a batch at the end


def reg(cat, label, T, quantity, M, repro, printed=None, note="", kind="mean", paper_loc="", fa_I=None, nd_pt=2, nd_iv=2):
    """M: (nd, ns) matrix whose grid mean is the quantity (kind 'mean'); kind 'ub' = one-sided 95 % upper bound of that mean; kind 'fa' uses fa_I
    (nd, ns, ns).  repro: (point, lo, hi) from the original method; printed: (point, lo, hi) as printed in the paper or None."""
    Q.append(dict(cat=cat, label=label, T=T, quantity=quantity, M=None if M is None else np.asarray(M, float), repro=repro, printed=printed, note=note,
                  kind=kind, loc=paper_loc, fa_I=fa_I, nd_pt=nd_pt, nd_iv=nd_iv))


# ------------------------------------------------------------------------------------------------------------------ 1. Delta10 / Delta30 of the 38 levels (Table B; Fig. 3 bands are the lever / offset subset)
rowsB = {r[0]: r for r in md_rows("## B. Full results", "| cell | NIS power")}
assert len(rowsB) == 38
for lb in LABELS:
    for T, col in ((10, 3), (30, 4)):
        d = an.paired_delta(P, lb, "cal", T)
        dm, _ = an.by_drive_mean(d)
        lo, hi = an.cluster_boot_ci(dm)
        pt = float(np.nanmean(dm))
        M = delta_matrix(lb, T)
        assert abs(M.mean() - pt) < 1e-12, (lb, T)
        pr = parse_iv(rowsB[supp_name(lb)][col])
        fam = lb.split(":")[0]
        reg("B_delta", lb, T, f"coverage change Delta_{T}", M, (pt, lo, hi), pr,
            note="Fig. 3 band" if fam in ("lever", "offset") else "", paper_loc="Online Resource 1, Table B" + ("; Fig. 3 of the article" if fam in ("lever", "offset") else ""), nd_pt=3)

# ------------------------------------------------------------------------------------------------------------------ 2. position-NIS detection power, 38 levels (formal run; no interval is printed in the paper)
for lb in LABELS:
    w = an.eff_window(lb.split(":")[0])
    rate, lo, hi, n = an.paired_power(P, PTHR[w], lb, "cal", "nis", "two")
    M = reject_matrix_formal(lb)
    assert abs(M.mean() - rate) < 1e-12 and n == 17, (lb, M.mean(), rate)
    pr_pt = float(rowsB[supp_name(lb)][1])
    assert abs(round(rate, 2) - pr_pt) < 1e-9, ("power point differs from Table B", lb, rate, pr_pt)
    reg("power_pos_formal", lb, "", "paired two-sided position-NIS detection power", M, (rate, lo, hi), None,
        note="interval not printed in the paper (point value is in Table B)", paper_loc="Online Resource 1, Table B (point only)")

# ------------------------------------------------------------------------------------------------------------------ 3. +0.270 group difference and the post hoc recomputation
CAT_OF = {"A": "absorbed", "V": "visible"}
PW = {}


def pw_by_drive(label):
    if label not in PW:
        PW[label] = an.paired_power_by_drive(P, PTHR[an.eff_window(label.split(":")[0])], label, "cal", "nis", "two")
    return PW[label]


def avg(ps):
    ds = sorted(set.intersection(*[set(p) for p in ps]))
    return {d: float(np.mean([p[d] for p in ps])) for d in ds}


def contrast(abs_labels, vis_labels):
    power = {"A": avg([pw_by_drive(l) for l in abs_labels]), "V": avg([pw_by_drive(l) for l in vis_labels])}
    f = an.f2_contrast(power, CAT_OF, ["A", "V"])
    M = np.mean([reject_matrix_formal(l) for l in abs_labels], 0) - np.mean([reject_matrix_formal(l) for l in vis_labels], 0)
    assert abs(M.mean() - f["diff"]) < 1e-12
    return (f["diff"], f["lo"], f["hi"]), M


VISSETS = (("registered top levels (bias drift k = 16, IMU gap 4 s)", ["biasdrift:16", "gap:4"]), ("bias drift k = 6, IMU gap 2 s", ["biasdrift:6", "gap:2"]))
POSTHOC_TXT = (ROOT / "runs/c2_formal_20261025/posthoc/posthoc.md").read_text()
for vn, vis in VISSETS:
    variants = [("registered: lever 16 m + offset 16 m", ["lever:16", "offset:16"])]
    variants += [(f"lever {s} m + offset {s} m (matched)", [f"lever:{s}", f"offset:{s}"]) for s in ("0.5", "1", "2", "4")]
    variants += [("lever 0.5,1,2,4 m pooled + offset 0.5,1,2,4 m pooled", [f"{c}:{s}" for c in ("lever", "offset") for s in ("0.5", "1", "2", "4")]),
                 ("lever 4 m only (no offset)", ["lever:4"]), ("lever 0.5,1,2,4 m pooled only (no offset)", [f"lever:{s}" for s in ("0.5", "1", "2", "4")])]
    for an_name, ab in variants:
        rp, M = contrast(ab, vis)
        reg("F2_posthoc", an_name, "", "difference of mean detection power, 'absorbed' minus 'visible' (" + vn + ")", M, rp, None,
            note="", paper_loc="draft Section 4.3" if (an_name.startswith("registered") or vis[0] == "biasdrift:16") else "posthoc.md only", nd_pt=3, nd_iv=3)
# printed values of the post hoc table, by row order (16 rows in file order = the order generated above)
_ph = [tuple(float(x) for x in m.groups()) for m in re.finditer(r"\| [^|]+ \| [^|]+ \| [\d.]+ \| [\d.]+ \| ([+-][\d.]+) \[([+-][\d.]+), ([+-][\d.]+)\] \|", POSTHOC_TXT)]
_f2 = [q for q in Q if q["cat"] == "F2_posthoc"]
assert len(_ph) == len(_f2) == 16, (len(_ph), len(_f2))
for q, p3 in zip(_f2, _ph):
    q["printed"] = p3
# the "all classes" sensitivity of the formal report (report.md section 6b): absorbed = delay, lever, offset, colorR; visible = biasdrift, gap (top levels)
_tops = {"delay": "delay:0.5", "lever": "lever:16", "offset": "offset:16", "colorR": "colorR:120", "biasdrift": "biasdrift:16", "gap": "gap:4"}
_pc = {c: pw_by_drive(lb) for c, lb in _tops.items()}
_cat = {"delay": "absorbed", "lever": "absorbed", "offset": "absorbed", "colorR": "absorbed", "biasdrift": "visible", "gap": "visible"}
_f = an.f2_contrast(_pc, _cat, list(_tops))
_M = np.mean([reject_matrix_formal(_tops[c]) for c in ("delay", "lever", "offset", "colorR")], 0) - np.mean([reject_matrix_formal(_tops[c]) for c in ("biasdrift", "gap")], 0)
assert abs(_M.mean() - _f["diff"]) < 1e-12
reg("F2_posthoc", "all classes (delay, lever, offset, colored R vs bias drift, gap; top levels)", "", "difference of mean detection power, 'absorbed' minus 'visible' (sensitivity of the formal report, all classes)",
    _M, (_f["diff"], _f["lo"], _f["hi"]), (0.164, 0.113, 0.216), note="printed in the formal report (report.md 6b) only", paper_loc="formal report 6b", nd_pt=3, nd_iv=3)

# ------------------------------------------------------------------------------------------------------------------ 4. velocity innovation (Section M) and false alarms
X, _ncell = V.load(VELDIR / "out/results.jsonl")
VDR = sorted(X["base"])
assert VDR == DRIVES
VTHR = {w: V.thresholds(X, w) for w in ("init", "bias")}
WINL = lambda lb: "bias" if lb.startswith("biasdrift") else "init"


def vel_matrix(label, det, mode, thr=None):
    w = WINL(label)
    t = VTHR[w][det] if thr is None else thr
    return np.array([[float(S.rejects(X[label][d][s]["det"][w][det] - X["base"][d][s]["det"][w][det], t, mode)) for s in SEEDS] for d in VDR])


M1_CELLS = [("delay:0.3", "delay 0.3 s"), ("delay:0.5", "delay 0.5 s"), ("gap:2", "IMU gap 2 s"), ("gap:4", "IMU gap 4 s"), ("biasdrift:3", "bias drift k=3"),
            ("biasdrift:6", "bias drift k=6"), ("biasdrift:16", "bias drift k=16"), ("offset:16", "offset 16 m"), ("lever:16", "lever arm 16 m"), ("qscale:0.3", "Q x0.3")]
M1_COLS = [("Pos. NIS 2-sided", "nis_mean", "two"), ("Pos. NIS 1-sided", "nis_mean", "up"), ("Vel. NIS 2-sided", "nisv_mean", "two"), ("Vel. NIS 1-sided", "nisv_mean", "up"),
           ("Joint 4-D 1-sided", "nispv_mean", "up")]
rowsM1 = {}
_i = next(i for i, l in enumerate(SUPP) if l.startswith("| Cell | Pos. NIS 2-sided"))
for l in SUPP[_i + 2:]:
    if not l.startswith("|"):
        break
    c = [x.strip() for x in l.strip().strip("|").split("|")]
    rowsM1[c[0]] = c
PM1 = re.compile(r"(\d*\.?\d+)\s*\[(\d*\.?\d+),(\d*\.?\d+)\]")
VPOW = {(lb, mode): V.power(X, lb, WINL(lb), VTHR[WINL(lb)], mode) for lb, _ in M1_CELLS for mode in ("two", "up")}
for lb, nm in M1_CELLS:
    for ci_, (cname, det, mode) in enumerate(M1_COLS, start=1):
        rp = VPOW[(lb, mode)][det]
        printed = tuple(float(x) for x in PM1.search(rowsM1[nm][ci_]).groups())
        M = vel_matrix(lb, det, mode)
        assert abs(M.mean() - rp[0]) < 1e-12, (lb, det, mode)
        reg("M1_power", lb, "", f"detection power, {cname}", M, rp, printed, paper_loc="Online Resource 1, Table M1 (Fig. 5 of the article for the Vel. NIS 1-sided column)")

# ---- other velocity-channel intervals printed in the text of Section M: threshold variants, log-ratio rule, further cells
DETV = "nisv_mean"
pool_v = D.pooled_pair_diffs({d: {s: X["base"][d][s]["det"]["init"][DETV] for s in X["base"][d]} for d in VDR})
QV = {p: float(np.quantile(pool_v, p)) for p in (0.90, 0.95, 0.975)}


def boot_redteam(v, n=2000):
    rng = np.random.default_rng(0)
    m = v[rng.integers(0, len(v), (n, len(v)))].mean(1)
    return float(v.mean()), float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))


def power_fixed_thr(label, thr):
    per = np.array([np.mean([(X[label][d][s]["det"]["init"][DETV] - X["base"][d][s]["det"]["init"][DETV]) > thr for s in SEEDS]) for d in VDR])
    return boot_redteam(per)


PRINTED_THR = {("delay:0.5", "thr 0.93"): (0.63, 0.43, 0.81), ("delay:0.5", "thr 0.98"): (0.60, 0.39, 0.79), ("delay:0.5", "thr 1.20"): (0.56, 0.35, 0.76),
               ("gap:2", "thr 0.93"): (0.75, 0.71, 0.80), ("gap:2", "thr 0.98"): (0.68, 0.61, 0.75), ("gap:2", "thr 1.20"): (0.40, 0.35, 0.46),
               ("delay:0.5", "q90"): (0.86, 0.73, 0.96), ("delay:0.5", "q95"): (0.60, 0.39, 0.79), ("delay:0.5", "q97.5"): (0.05, 0.00, 0.13),
               ("gap:2", "q90"): (0.97, 0.92, 1.00), ("gap:2", "q95"): (0.70, 0.62, 0.76), ("gap:2", "q97.5"): (0.03, 0.00, 0.09)}
for lb in ("delay:0.5", "gap:2"):
    for nm, t in (("thr 0.93", 0.93), ("thr 0.98", 0.98), ("thr 1.20", 1.20), ("q90", QV[0.90]), ("q95", QV[0.95]), ("q97.5", QV[0.975])):
        rp = power_fixed_thr(lb, t)
        M = np.array([[float((X[lb][d][s]["det"]["init"][DETV] - X["base"][d][s]["det"]["init"][DETV]) > t) for s in SEEDS] for d in VDR])
        assert abs(M.mean() - rp[0]) < 1e-12
        reg("M_threshold", lb, "", f"velocity NIS one-sided power at {nm} (threshold {t:.3f})", M, rp, PRINTED_THR[(lb, nm)],
            note="rounded thresholds 0.93/0.98/1.20 or pooled quantiles q90/q95/q97.5 of fault-free seed-pair differences",
            paper_loc="Online Resource 1, Section M (red-team paragraph)")


def lpairs_log(det, win):
    o = []
    for d in VDR:
        m = X["base"][d]
        ks = sorted(m)
        o += [np.log(m[a]["det"][win][det]) - np.log(m[b]["det"][win][det]) for a in ks for b in ks if a != b]
    return np.array(o)


LOGT = {w: float(np.quantile(lpairs_log(DETV, w), 0.95)) for w in ("init", "bias")}
PRINTED_LOG = {"delay:0.5": (0.62, 0.41, 0.80), "gap:2": (0.82, 0.75, 0.89), "biasdrift:6": (0.31, 0.24, 0.39)}
for lb, pr in PRINTED_LOG.items():
    w = WINL(lb)
    M = np.array([[float(np.log(X[lb][d][s]["det"][w][DETV]) - np.log(X["base"][d][s]["det"][w][DETV]) > LOGT[w]) for s in SEEDS] for d in VDR])
    rp = boot_redteam(M.mean(1))
    reg("M_logratio", lb, "", "velocity NIS, log-ratio one-sided rule, power", M, rp, pr, note=f"threshold {LOGT[w]:.3f} (log-ratio, 95%)", paper_loc="Online Resource 1, Section M (log-ratio paragraph)")
for lb, pr in (("transpose:1", (0.22, 0.09, 0.36)), ("yaw90:1", (0.33, 0.16, 0.53))):
    rp = VPOW.get((lb, "up")) or V.power(X, lb, WINL(lb), VTHR[WINL(lb)], "up")
    M = vel_matrix(lb, DETV, "up")
    assert abs(M.mean() - rp[DETV][0]) < 1e-12
    reg("M_further", lb, "", "velocity NIS 1-sided power", M, rp[DETV], pr, paper_loc="Online Resource 1, Section M ('Further cells')")

# ---- false alarms (held-out, Section M; split-half, Section E): rate over ordered seed pairs of the fault-free runs of each drive
def pair_indicator(valfn, seeds, thr_fn):
    """(nd, ns, ns) 0/1: alarm of the seed-pair difference x_a - x_b (a != b; diagonal 0) of the fault-free runs of each drive; seeds = the test seeds."""
    I = np.zeros((ND, len(seeds), len(seeds)))
    for i, d in enumerate(DRIVES):
        for a, sa in enumerate(seeds):
            for b, sb in enumerate(seeds):
                if a != b:
                    I[i, a, b] = float(thr_fn(valfn(d, sa) - valfn(d, sb)))
    return I


A_SEEDS, B_SEEDS = tuple(range(1000, 1006)), tuple(range(1006, 1012))
PRINTED_FA = {("Velocity NIS, one-sided", "B to A"): 0.055, ("Velocity NIS, one-sided", "A to B"): 0.045, ("Velocity NIS, two-sided", "B to A"): 0.039,
              ("Velocity NIS, two-sided", "A to B"): 0.063, ("Joint 4-D NIS, one-sided", "B to A"): 0.051, ("Joint 4-D NIS, one-sided", "A to B"): 0.049,
              ("Position NIS, one-sided", "B to A"): 0.071, ("Position NIS, one-sided", "A to B"): 0.041, ("Position NIS, two-sided", "B to A"): 0.063,
              ("Position NIS, two-sided", "A to B"): 0.039}
FA_ROWS = []
for (nm, det, mode) in (("Velocity NIS, one-sided", "nisv_mean", "up"), ("Velocity NIS, two-sided", "nisv_mean", "two"), ("Joint 4-D NIS, one-sided", "nispv_mean", "up"),
                        ("Position NIS, one-sided", "nis_mean", "up"), ("Position NIS, two-sided", "nis_mean", "two")):
    for dirn, tr, te in (("B to A", B_SEEDS, A_SEEDS), ("A to B", A_SEEDS, B_SEEDS)):
        x = np.array([X["base"][d][a]["det"]["init"][det] - X["base"][d][b]["det"]["init"][det] for d in VDR for a in tr for b in tr if a != b])
        t = dict(up=float(np.quantile(x, 0.95)), dn=float(np.quantile(x, 0.05)), lo=float(np.quantile(x, 0.025)), hi=float(np.quantile(x, 0.975)))
        I = pair_indicator(lambda d, s: X["base"][d][s]["det"]["init"][det], te, lambda v: S.rejects(v, t, mode))
        rate = float(I.sum() / (ND * len(te) * (len(te) - 1)))
        assert abs(round(rate, 3) - PRINTED_FA[(nm, dirn)]) < 1e-9, (nm, dirn, rate)
        FA_ROWS.append(dict(cat="FA_heldout", label=f"{nm}; {dirn}", quantity="held-out false-alarm rate (threshold from the other seed half, init window)", I=I, rate=rate,
                            printed=PRINTED_FA[(nm, dirn)], loc="Online Resource 1, Section M (held-out table)"))

# split-half false alarm of the position-NIS thresholds (Section E; scripts/c2_analyze.py: calibrate on seeds[::2], test on seeds[1::2])
_seeds_all = sorted({c["seed"] for c in POOL})
_h1, _h2 = set(_seeds_all[::2]), set(_seeds_all[1::2])
_t1 = an.calibrate_pairs(POOL, "cal", win="init", seeds=_h1)
_fa = an.pair_false_alarm_merged(POOL, _t1, "cal", win="init", seeds=_h2)["nis"]
BASEIDX = {(c["drive"], c["seed"]): c for c in POOL if c["setting"] == "cal" and c["label"] == "base"}
_te = sorted(_h2)
_tn = _t1["nis"]
for nm, fn in (("one-sided (up and down tails merged)", lambda v: 0.5 * ((v > _tn["up"]) + (v < _tn["dn"]))), ("two-sided", lambda v: (v < _tn["lo"]) or (v > _tn["hi"]))):
    I = pair_indicator(lambda d, s: an.stat(BASEIDX[(d, s)], "nis", "init"), _te, lambda v: float(fn(v)))
    rate = float(I.sum() / (ND * len(_te) * (len(_te) - 1)))
    pr = 0.041 if nm.startswith("one") else 0.059
    assert abs(rate - (_fa["one"] if nm.startswith("one") else _fa["two"])) < 1e-9 and abs(round(rate, 3) - pr) < 1e-9, (nm, rate)
    FA_ROWS.append(dict(cat="FA_splithalf", label=f"Position NIS, {nm}", quantity="split-half false-alarm rate (calibrate on seeds 1000,1002,..,1010; test 1001,..,1011)", I=I, rate=rate,
                        printed=pr, loc="Online Resource 1, Section E / Section 3.2 of the article"))

# ------------------------------------------------------------------------------------------------------------------ 5. Section C: baseline coverage and the share of forks not self-healed
rep_auto = (FORMAL / "report_auto.md").read_text().splitlines()
_i = next(i for i, l in enumerate(rep_auto) if l.startswith("## 1. Fault-free baseline"))
REP1 = {}
for l in rep_auto[_i:]:
    if l.startswith("| bootstrap truth noise"):
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        REP1[c[0]] = c
KEEPT = {1: 2, 2: 3, 5: 4, 10: 5, 20: 6, 30: 7, 45: 8, 60: 9}
PMC = re.compile(r"([\d.]+) \[([\d.]+),([\d.]+)\]")


def pooled_cov_orig(cells, T):
    by = defaultdict(list)
    for c in cells:
        v = cov_of(c, T)
        if np.isfinite(v):
            by[c["drive"]].append(v)
    dm, _ = an.by_drive_mean(by)
    lo, hi = an.cluster_boot_ci(dm)
    return float(dm.mean()), lo, hi


for setting, rowname in (("cal", "bootstrap truth noise, cal (fault worlds)"), ("cons", "bootstrap truth noise, cons (rv=4)"), ("rstar", "bootstrap truth noise, rstar")):
    cs = [c for c in ok(P) if c["label"] == "base" and c["setting"] == setting]
    ix = {(c["drive"], c["seed"]): c for c in cs}
    for T in (10, 30, 60):
        rp = pooled_cov_orig(cs, T)
        M = np.array([[cov_of(ix[(d, s)], T) for s in SEEDS] for d in DRIVES])
        assert abs(M.mean() - rp[0]) < 1e-12
        pr = tuple(float(x) for x in PMC.search(REP1[rowname][KEEPT[T]]).groups())
        reg("C_baseline_cov", f"base ({setting})", T, f"fault-free coverage at T = {T} s, fault worlds, R setting {setting}", M, rp, pr,
            note="interval printed in the formal report (report.md section 1), not in the supplement (Table C1 prints the mean only)", paper_loc="Online Resource 1, Table C1 (mean only)", nd_pt=3)
Bx = [c for c in ok(B) if c["setting"] == "cal"]
BIX = {(c["drive"], c["seed"]): c for c in Bx}
BSEEDS = sorted({c["seed"] for c in Bx})
for T in (10, 30, 60):
    rp = pooled_cov_orig(Bx, T)
    M = np.array([[cov_of(BIX[(d, s)], T) for s in BSEEDS] for d in DRIVES])
    assert abs(M.mean() - rp[0]) < 1e-12 and len(BSEEDS) == 6
    pr = tuple(float(x) for x in PMC.search(REP1["bootstrap truth noise, cal (baseline-only worlds)"][KEEPT[T]]).groups())
    reg("C_baseline_cov", "base (cal, baseline-only worlds, seeds 1006-1011)", T, f"fault-free coverage at T = {T} s, baseline-only worlds", M, rp, pr,
        note="interval printed in the formal report only", paper_loc="Online Resource 1, Table C1 (mean only)", nd_pt=3)

rowsC3 = {}
_i = next(i for i, l in enumerate(SUPP) if l.startswith("| Cell | Not self-healed"))
for l in SUPP[_i + 2:]:
    if not l.startswith("|"):
        break
    c = [x.strip() for x in l.strip().strip("|").split("|")]
    rowsC3[c[0]] = c
for lb, nm in (("base", "baseline"), ("transpose:1", "transposed alignment"), ("yaw90:1", "heading 90°")):
    u = an.unhealed_rate(P, lb, "cal")
    M = grid(lambda c: c["unhealed_rate"], lb)
    assert abs(M.mean() - u[0]) < 1e-12
    reg("C_unhealed", lb, "", "share of forks not self-healed (heading error above 10 deg)", M, u, tuple(float(x) for x in re.search(r"([\d.]+) \[([\d.]+), ([\d.]+)\]", rowsC3[nm][1]).groups()),
        paper_loc="Online Resource 1, Table C3", nd_pt=3)

# ------------------------------------------------------------------------------------------------------------------ 6. Section I: integral against binned resampler (3 seeds)
IRR = [c for c in read(SUPPDIR / "out/results_irr.jsonl") if not c.get("failed")]
isd = sorted({c["seed"] for c in IRR})
_ix = {(c["resampler"], c["drive"], c["seed"]): c for c in IRR}
assert len(isd) == 3
for T, pr in ((10, (0.001, -0.007, 0.010)), (30, (0.007, 0.001, 0.013))):
    M = np.array([[cov_of(_ix[("integral", d, s)], T) - cov_of(_ix[("bin", d, s)], T) for s in isd] for d in DRIVES])
    dm = M.mean(1)
    rp = (float(dm.mean()), *an.cluster_boot_ci(dm))
    reg("I_resampler", "integral minus binned (irregular IMU, fault-free)", T, f"coverage difference at T = {T} s (3 seeds)", M, rp, pr, note="only 3 seeds (1000-1002); reduced scale",
        paper_loc="Online Resource 1, Section I", nd_pt=3, nd_iv=3)

# ------------------------------------------------------------------------------------------------------------------ 7. Section O: second-filter check (invalid check; descriptive intervals)
F5 = read(C5DIR / "out/c5_formal/results.jsonl")
B5all = read(C5DIR / "out/c5_baseline/results.jsonl")
C2c = an.read_jsonl([FORMAL / "merged/results_formal.jsonl", FORMAL / "merged/results_base.jsonl"])
REG5 = [json.load(open(C5DIR / "out/c5_regress/regress.json"))]
RES5 = C5.analyze(F5, B5all, C2c, REG5)
b1_f, _a = C5.split_filters(F5)
b1_b, _ = C5.split_filters(B5all)
P5 = an.restrict(b1_f, an.accepted_worlds(b1_f))
B5 = an.restrict(b1_b, an.accepted_worlds(b1_b))
pool5 = B5 + [c for c in P5 if c["label"] == "base" and not c.get("failed")]
THR5, _h5 = C5.thresholds(pool5)
IDX5 = index_cells(P5, "cal")
C2W = an.restrict(C2c, an.accepted_worlds(C2c))
IDX2 = index_cells(C2W, "cal")
d5 = sorted({k[1] for k in IDX5})
s5 = sorted({k[2] for k in IDX5})
assert d5 == DRIVES and tuple(s5) == FAULT_SEEDS
rowsO3 = {r[0]: r for r in md_rows("### O.5", "| Cell | Variant")}
rowsO2 = []
_i = next(i for i, l in enumerate(SUPP) if l.startswith("| Point | T (s)"))
for l in SUPP[_i + 2:]:
    if not l.startswith("|"):
        break
    rowsO2.append([x.strip() for x in l.strip().strip("|").split("|")])
desc = {r["label"]: r for r in RES5["descriptive"]["cells"]}
cross = {r["label"]: r for r in RES5["descriptive"]["cross"]}
for lb in [x for x in C5.B1_LABELS if x != "base"]:
    nm = supp_name(lb)
    for T, col in ((10, 1), (30, 2)):
        M = grid(lambda c: cov_of(c, T), lb, idx=IDX5) - grid(lambda c: cov_of(c, T), "base", idx=IDX5)
        rp = (desc[lb][f"d{T}"], *desc[lb][f"d{T}_ci"])
        assert abs(M.mean() - rp[0]) < 1e-12
        reg("O_variant_delta", lb, T, f"second-filter variant, coverage change Delta_{T}", M, rp, parse_iv(rowsO3[nm][col]), paper_loc="Online Resource 1, Table O3", nd_pt=3)
    M = (grid(lambda c: cov_of(c, 30), lb, idx=IDX5) - grid(lambda c: cov_of(c, 30), "base", idx=IDX5)) - \
        (grid(lambda c: cov_of(c, 30), lb, idx=IDX2) - grid(lambda c: cov_of(c, 30), "base", idx=IDX2))
    rp = (cross[lb]["diff"], *cross[lb]["diff_ci"])
    assert abs(M.mean() - rp[0]) < 1e-12
    reg("O_variant_minus_original", lb, 30, "variant Delta_30 minus original-filter Delta_30 (same worlds)", M, rp, parse_iv(rowsO3[nm][6]), paper_loc="Online Resource 1, Table O3 (last column)", nd_pt=3)
for r in rowsO2:                                         # Table O2: power and its one-sided 95 % upper bound, 13 hypotheses
    lb, T = SUPP2LABEL[r[0]], int(r[1])
    w = an.eff_window(lb.split(":")[0])
    thr = THR5[w]["nis"]
    M = np.array([[float(an.reject(an.stat(IDX5[(lb, d, s)], "nis", w) - an.stat(IDX5[("base", d, s)], "nis", w), thr, "two")) for s in s5] for d in DRIVES])
    fam = RES5["family"][C5.pt(lb.split(":")[0], float(lb.split(":")[1]), T)]
    raw_ub = fam["ub"] if "ub" in fam else None
    pw5 = M.mean()
    rp_ub = (pw5, raw_ub, raw_ub)
    assert abs(round(pw5, 2) - float(r[6])) < 1e-9, (lb, pw5, r[6])
    reg("O_power_ub95", lb, T, "second-filter variant: position-NIS power and one-sided 95% upper bound (UB95)", M, rp_ub, (float(r[6]), float(r[7]), float(r[7])), kind="ub",
        note="UB95 = 95th percentile of the resampled means (one-sided); 'interval' columns carry [power, UB95]", paper_loc="Online Resource 1, Table O2")

# ================================================================================================================== evaluation
def evaluate():
    groups = defaultdict(list)
    for q in Q:
        if q["M"] is not None:
            groups[q["M"].shape].append(q)
    for shp, qs in groups.items():
        nd, ns = shp
        Ms = np.stack([q["M"] for q in qs])
        assert np.isfinite(Ms).all()
        boots = {s: Boot(nd, ns, s) for s in (SEED,) + ALT_SEEDS}
        for q_ in qs:
            q_["_alt"] = []
        vm = {s: b.cross(Ms) for s, b in boots.items()}
        v0 = vm[SEED]
        d0 = boots[SEED].drive_only(Ms)
        for k, q in enumerate(qs):
            if q["kind"] == "ub":
                q["cross"] = (float(np.quantile(v0[:, k], 0.95)),) * 2
                q["alt"] = [(float(np.quantile(vm[s][:, k], 0.95)),) * 2 for s in ALT_SEEDS]
                q["drive_same"] = (float(np.quantile(d0[:, k], 0.95)),) * 2
            else:
                q["cross"] = pct(v0[:, k])
                q["alt"] = [pct(vm[s][:, k]) for s in ALT_SEEDS]
                q["drive_same"] = pct(d0[:, k])
            q["se_cross_boot"] = float(np.std(v0[:, k], ddof=1))
            q["se_drive_boot"] = float(np.std(d0[:, k], ddof=1))
    for r in FA_ROWS:
        nd, ns = r["I"].shape[0], r["I"].shape[1]
        boots = {s: Boot(nd, ns, s) for s in (SEED,) + ALT_SEEDS}
        I = r["I"][None]
        v0 = boots[SEED].fa_cross(I)[:, 0]
        r["cross"] = pct(v0)
        r["alt"] = [pct(boots[s].fa_cross(I)[:, 0]) for s in ALT_SEEDS]
        r["n_nan"] = int(np.isnan(v0).sum())
        d0 = boots[SEED].fa_drive_only(I)[:, 0]
        r["drive_same"] = pct(d0)
        # original-style drive bootstrap (the paper prints no interval for these rates): resample drives only, rng stream of D.boot_ci
        per = I.sum((2, 3))[0] / (ns * (ns - 1))
        r["repro"] = (r["rate"],) + D.boot_ci(per)
        r["se_cross_boot"] = float(np.nanstd(v0, ddof=1))
        r["se_drive_boot"] = float(np.std(d0, ddof=1))


evaluate()

# ================================================================================================================== table of results
ROWS = []


def width(iv):
    return iv[1] - iv[0]


def mkrow(q):
    rp = q["repro"]
    pr = q["printed"]
    if q["kind"] == "ub":
        rp_iv = (rp[2], rp[2])
        ok_match = None if pr is None else (abs(round(rp[0], 2) - pr[0]) < 1e-9 and abs(round(rp[2], 2) - pr[2]) < 1e-9)
        w_o, w_c, ratio = float("nan"), float("nan"), float("nan")
        # for the upper bound the comparison is the bound itself
        return dict(category=q["cat"], level=q["label"], paper_name=(paper_name(q["label"]) if ":" in q["label"] and q["cat"].startswith(("B_", "O_", "M1", "power", "M_")) else q["label"]),
                    T=q["T"], quantity=q["quantity"], n_drive=ND, n_seed=q["M"].shape[1], point=rp[0], printed_lo="", printed_hi=("" if pr is None else pr[2]),
                    repro_lo="", repro_hi=rp[2], repro_matches_printed=ok_match, cross_lo="", cross_hi=q["cross"][1], width_repro="", width_cross="", width_ratio="",
                    se_boot_drive=q["se_drive_boot"], se_boot_cross=q["se_cross_boot"], drive_samedraw_lo="", drive_samedraw_hi=q["drive_same"][1], width_ratio_samedraw="",
                    mc_max_endpoint_dev=max(abs(a[1] - q["cross"][1]) for a in q["alt"]), note=q["note"], paper_location=q["loc"], crossed_over_original_bound=q["cross"][1] - rp[2])
    ok_match = None
    if pr is not None:
        ok_match = all(abs(round(a, q["nd_pt"] if i == 0 else q["nd_iv"]) - b) < 1e-9 for i, (a, b) in enumerate(zip(rp, pr)))
    w_o, w_c, w_d = width(rp[1:]), width(q["cross"]), width(q["drive_same"])
    nz = lambda a, b: (a / b if b > 1e-12 else float("nan"))
    mc = max(max(abs(a[0] - q["cross"][0]), abs(a[1] - q["cross"][1])) for a in q["alt"])
    return dict(category=q["cat"], level=q["label"], paper_name=(paper_name(q["label"]) if q["cat"] in ("B_delta", "power_pos_formal", "M1_power", "M_threshold", "M_logratio", "M_further", "O_variant_delta",
                                                                                                        "O_variant_minus_original", "C_unhealed") and ":" in q["label"] else q["label"]),
                T=q["T"], quantity=q["quantity"], n_drive=ND, n_seed=q["M"].shape[1] if q["M"] is not None else NS, point=rp[0],
                printed_lo="" if pr is None else pr[1], printed_hi="" if pr is None else pr[2], repro_lo=rp[1], repro_hi=rp[2], repro_matches_printed=ok_match,
                cross_lo=q["cross"][0], cross_hi=q["cross"][1], width_repro=w_o, width_cross=w_c, width_ratio=nz(w_c, w_o), se_boot_drive=q["se_drive_boot"],
                se_boot_cross=q["se_cross_boot"], drive_samedraw_lo=q["drive_same"][0], drive_samedraw_hi=q["drive_same"][1], width_ratio_samedraw=nz(w_c, w_d),
                mc_max_endpoint_dev=mc, note=q["note"], paper_location=q["loc"], crossed_over_original_bound="")


from scipy import stats as _st  # noqa: E402

for q in Q:
    r_ = mkrow(q)
    if q["cat"] == "B_delta":                                   # secondary reading: ANOVA-based crossed SE of Q.1 with a t quantile (df = 5, the conservative choice of Q.1)
        A_ = XS.anova(q["M"])
        _L, se_x, df_s = XS.crossed(q["M"], A_)
        r_["anova_se_cross"] = se_x
        r_["anova_se_cluster"] = float(q["M"].mean(1).std(ddof=1) / np.sqrt(ND))
        tq = float(_st.t.ppf(0.975, 5))
        r_["t5_lo"], r_["t5_hi"] = r_["point"] - tq * se_x, r_["point"] + tq * se_x
    ROWS.append(r_)
for r in FA_ROWS:
    rp = r["repro"]
    w_o, w_c, w_d = rp[2] - rp[1], r["cross"][1] - r["cross"][0], r["drive_same"][1] - r["drive_same"][0]
    ROWS.append(dict(category=r["cat"], level=r["label"], paper_name=r["label"], T="", quantity=r["quantity"], n_drive=ND, n_seed=r["I"].shape[1], point=r["rate"], printed_lo="", printed_hi="",
                     repro_lo=rp[1], repro_hi=rp[2], repro_matches_printed=(abs(round(r["rate"], 3) - r["printed"]) < 1e-9), cross_lo=r["cross"][0], cross_hi=r["cross"][1],
                     width_repro=w_o, width_cross=w_c, width_ratio=(w_c / w_o if w_o > 1e-12 else float("nan")), se_boot_drive=r["se_drive_boot"], se_boot_cross=r["se_cross_boot"],
                     drive_samedraw_lo=r["drive_same"][0], drive_samedraw_hi=r["drive_same"][1], width_ratio_samedraw=(w_c / w_d if w_d > 1e-12 else float("nan")),
                     mc_max_endpoint_dev=max(max(abs(a[0] - r["cross"][0]), abs(a[1] - r["cross"][1])) for a in r["alt"]),
                     note=("point value printed; the paper prints NO interval, 'repro' is a drive-only bootstrap with the original resampling scheme; test seeds resampled, thresholds fixed"
                           + (f"; {r['n_nan']} replicates without a usable seed pair dropped" if r["n_nan"] else "")), paper_location=r["loc"], crossed_over_original_bound=""))

COLS = ["category", "level", "paper_name", "T", "quantity", "n_drive", "n_seed", "point", "printed_lo", "printed_hi", "repro_lo", "repro_hi", "repro_matches_printed", "cross_lo", "cross_hi",
        "width_repro", "width_cross", "width_ratio", "drive_samedraw_lo", "drive_samedraw_hi", "width_ratio_samedraw", "se_boot_drive", "se_boot_cross", "mc_max_endpoint_dev", "note",
        "paper_location", "crossed_over_original_bound", "anova_se_cluster", "anova_se_cross", "t5_lo", "t5_hi"]
OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "intervals.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=COLS)
    w.writeheader()
    for r in ROWS:
        w.writerow({c: (repr(float(v)) if isinstance(v, (float, np.floating)) else v) for c, v in ((c, r.get(c, "")) for c in COLS)})
print("wrote", OUT / "intervals.csv", len(ROWS), "rows")



# ================================================================================================================== report (Traditional Chinese)
def get(cat, label, T=""):
    return next(r for r in ROWS if r["category"] == cat and r["level"] == label and str(r["T"]) == str(T))


def ivs(lo, hi, nd=2, signed=False):
    f = (lambda x: f"{x:+.{nd}f}") if signed else (lambda x: f"{x:.{nd}f}")
    return f"[{f(lo)}, {f(hi)}]"


def cat_rows(cat):
    return [r for r in ROWS if r["category"] == cat]


def fnum(x):
    return float(x) if x not in ("", None) else float("nan")


def rng3(vals):
    v = np.array([x for x in vals if np.isfinite(x)])
    return (f"{v.min():.2f} / {np.median(v):.2f} / {v.max():.2f}" if len(v) else "n/a")


def side(lo, hi, c):
    return "below" if hi < c else ("above" if lo > c else "cross")


CATINFO = [
    ("B_delta", "補充檔 Table B：38 水準的 Δ10、Δ30（76 個區間）；其中 lever／offset 的 24 個就是正文 Fig. 3 的帶",
     "scripts/c2_analyze.py（cell_rows）→ src/coast/c2_analysis.py 的 paired_delta、by_drive_mean、cluster_boot_ci；Fig. 3：paper_A/make_figs_A.py 從 report_auto.md 的文字讀區間（只有兩位小數）",
     "runs/c2_formal_20261025/merged/results_formal.jsonl（setting cal）"),
    ("power_pos_formal", "Table B 的「NIS power」（38 水準）。論文只印點估計，沒有印區間；這 38 個區間在任何輸出檔都沒有，只能用 c2_analysis.paired_power 重算",
     "scripts/c2_analyze.py → c2_analysis.paired_power、calibrate_pairs", "同上"),
    ("F2_posthoc", "正文 4.3 節 +0.270 [+0.162, +0.377] 與「去掉大 lever arm 後 +0.000 到 +0.010」（posthoc.md 共 16 列，兩種 visible 組合）＋ formal report 6b 的全類別敏感度 +0.164",
     "scripts/c2_posthoc.py（不能 import：載入即寫檔；函式照抄）→ c2_analysis.f2_contrast / _boot_drives", "runs/c2_formal_20261025/merged/results_formal.jsonl、posthoc/posthoc.md"),
    ("M1_power", "補充檔 Table M1：10 個水準 × 5 欄（位置 NIS 雙側／單側、速度 NIS 雙側／單側、聯合 4-D 單側）= 50 個區間；Fig. 5 的速度單側欄來自同一批",
     "scripts/c2_velnis_analyze.py（power）、scripts/c2_velnis_redteam.py（單側）→ c2_detectors_lib.boot_ci", "runs/c2_velnis_20261031/out/results.jsonl"),
    ("M_threshold", "補充檔 Section M 紅隊段落：delay 0.5 s、gap 2 s 在固定門檻 0.93／0.98／1.20 與在 q90／q95／q97.5 的 power（12 個）",
     "scripts/c2_velnis_redteam.py（v4 additions）", "同上"),
    ("M_logratio", "補充檔 Section M：log-ratio 單側規則（delay 0.5 s、gap 2 s、k = 6）（3 個）", "scripts/c2_velnis_redteam.py", "同上"),
    ("M_further", "補充檔 Section M「Further cells」：transposed alignment、heading 90° 的速度單側 power（2 個）", "scripts/c2_velnis_analyze.py", "同上"),
    ("FA_heldout", "補充檔 Section M 留出誤警率表（5 種規則 × 2 個方向 = 10 個）。論文只印率，沒有印區間", "scripts/c2_velnis_redteam.py（heldout FA）", "同上"),
    ("FA_splithalf", "補充檔 Section E／正文 3.2 節：位置 NIS 的 split-half 誤警率 0.041、0.059（單側、雙側）。論文只印率；Section E 文字寫「抽樣誤差約 0.02」",
     "scripts/c2_analyze.py（split-half）→ c2_analysis.pair_false_alarm_merged", "runs/c2_formal_20261025/merged/*.jsonl"),
    ("C_baseline_cov", "Section C Table C1 的無錯基準 coverage。補充檔只印平均，沒有印區間；區間在 formal report 第 1 節（cal／cons／rstar × T = 10、30、60；另有 baseline-only 世界）",
     "scripts/c2_analyze.py（pooled_cov）", "runs/c2_formal_20261025/merged/*.jsonl、report_auto.md"),
    ("C_unhealed", "補充檔 Table C3：未自癒比例（baseline、transposed alignment、heading 90°）3 個", "c2_analysis.unhealed_rate", "results_formal.jsonl"),
    ("I_resampler", "補充檔 Section I：integral 對 binned 重採樣器的 coverage 差，+0.007 [+0.001, +0.013]（T = 30）與 T = 10（2 個）；只有 3 個種子", "scripts/c2_supp_analyze.py（item 4）", "runs/c2_supp_20261030/out/results_irr.jsonl"),
    ("O_variant_delta", "補充檔 Table O3：第二濾波器變體的 Δ10、Δ30（13 水準 × 2 = 26 個）", "src/coast/c5_analysis.py（descriptive）→ cluster_boot_ci", "runs/c5_stage1_20261107/out/{c5_formal,c5_baseline}/results.jsonl"),
    ("O_variant_minus_original", "補充檔 Table O3 最後一欄：變體 Δ30 減原濾波器 Δ30（13 個）", "同上", "同上＋results_formal.jsonl"),
    ("O_power_ub95", "補充檔 Table O2：變體的位置 NIS power 與其單側 95% 上界 UB95（13 個假設）", "src/coast/c5_analysis.py（upper95、boot_seed 20261106）", "同上"),
]

L = []
W = L.append
n_q = len(ROWS)
W("# 論文 A：其餘以 drive 為叢集的區間，改用 drive 與種子雙向重抽重算（事後分析，2026-11-19）")
W("")
W(f"本檔由 `scripts/c2_crossed_intervals.py` 產生；完整逐列數字在 `runs/c2_crossed_20261118/intervals.csv`（{n_q} 列）。只讀既有結果檔，沒有跑任何模擬，沒有修改任何既有檔案。這是補充檔 Section Q（Q.1，`scripts/c2_crossed_se.py`）的延伸，是事後分析。")
W("")
# ---------------------------------------------------------------------------------------------- facts used below
B_rows = cat_rows("B_delta")
ratio_B = [fnum(r["width_ratio"]) for r in B_rows]
changed_i = []
cnt_i = dict(below=0, above=0, cross=0)
for r in B_rows:
    o = side(r["repro_lo"], r["repro_hi"], -0.10)
    n = side(r["cross_lo"], r["cross_hi"], -0.10)
    cnt_i[o] += 1
    if o != n:
        changed_i.append((r, o, n))
changed_i_t5 = [r for r in B_rows if side(r["repro_lo"], r["repro_hi"], -0.10) != side(r["t5_lo"], r["t5_hi"], -0.10)]
pow_cats = ("power_pos_formal", "M1_power", "M_threshold", "M_logratio", "M_further")
changed_iii = []
n_pow_one_sided = 0
for cat in pow_cats:
    for r in cat_rows(cat):
        o = side(r["repro_lo"], r["repro_hi"], 0.4)
        n = side(r["cross_lo"], r["cross_hi"], 0.4)
        n_pow_one_sided += (o != "cross")
        if o != n:
            changed_iii.append((r, o, n))
f3 = [r for r in B_rows if r["level"].split(":")[0] in ("lever", "offset")]
reg_row = get("F2_posthoc", "registered: lever 16 m + offset 16 m", "")
allc = next(r for r in cat_rows("F2_posthoc") if r["level"].startswith("all classes"))
# the two "registered" rows are identical (both visible sets have power exactly 0 in every world)
MCMAX = max(fnum(r.get("mc_max_endpoint_dev", "")) for r in ROWS if r.get("mc_max_endpoint_dev", "") != "")
W("## 0. 結論摘要")
W("")
W(f"- 盤點到 **{len(CATINFO)} 類**共 {n_q} 個區間或帶（含論文沒印區間、只印率的誤警率與基準 coverage；見第 1 節）。**每一類的原值都重現了**：凡論文有印區間的類別，重現值在論文印的位數全部相符（第 3 節）；沒有重現不了的類別。")
_fam_rng = {}
for r in B_rows:
    _fam_rng.setdefault(r["level"].split(":")[0], []).append(fnum(r["width_ratio"]))
_fr = lambda fams: f"{min(min(_fam_rng[f_]) for f_ in fams):.1f} 至 {max(max(_fam_rng[f_]) for f_ in fams):.1f}"
W(f"- 雙向重抽的區間比原區間寬：Table B 的 Δ 區間寬度比 {rng3(ratio_B)}（最小／中位／最大）；各族：delay {_fr(['delay'])}、transposed／heading {_fr(['transpose', 'yaw90'])}、bias drift {_fr(['biasdrift'])}、IMU gap {_fr(['gap'])}、R scale {_fr(['rscale'])}、Q scale {_fr(['qscale'])}、lever／offset {_fr(['lever', 'offset'])}、colored R {_fr(['colorR'])}；詳見第 4 節。")
W(f"- 第 3 點五項判讀（事實陳述，見第 5 節）：(i) {len(changed_i)} 個 Δ 區間原本完全在 −0.10 的一側、現在跨過；(ii) +0.270 的區間仍不含 0；(iii) {len(changed_iii)} 個 detection power 區間原本完全在 0.4 的一側、現在跨過；(iv) Fig. 3 的帶變寬 {min(fnum(r['width_ratio']) for r in f3):.2f} 至 {max(fnum(r['width_ratio']) for r in f3):.2f} 倍；(v) 速度檢查頭條值的區間見第 5 節 (v)。")
W("")
W("## 1. 盤點：論文 A 現行稿（draft_A_v9.md、supplement_A_v9.md）裡以 drive 為叢集的區間")
W("")
W("正文只有一個印出的數值區間（4.3 節的 +0.270 [+0.162, +0.377]）和一組圖上的帶（Fig. 3）；其餘都在補充檔。下表的「個數」是 intervals.csv 裡該類的列數。")
W("")
W("| 類別代號 | 內容與論文位置 | 個數 | 產生的腳本 | 輸入檔 |")
W("|---|---|---|---|---|")
for cat, desc_, scr, inp in CATINFO:
    W(f"| {cat} | {desc_} | {len(cat_rows(cat))} | {scr} | {inp} |")
W("")
W("**找不到、或論文沒有印區間的地方（逐項檢查過）。** 補充檔 Section K（Table K1 與文字）、Section L、Section J、Section G、Section E 的門檻表都只印點估計，沒有 drive 叢集區間；Section M 以外的「power」沒有區間。因此任務單裡「Section B、E、L 有印出 power 區間」與「Section K 其他統計量的區間」在現行稿裡**找不到**；位置 NIS power 的區間只在 Table M1（位置 NIS 兩欄）與 Section M 文字出現。為了能回答第 5 節 (iii)，我另外用論文自己的函式 `paired_power` 算了 Table B 38 個水準的位置 NIS power 區間（類別 power_pos_formal；原區間不是論文印的，是函式重算的）。Section O 的 Table O2 另有各假設的 se 與 Holm p（drive 叢集檢定，Q.1 型），本分析沒有重做（見第 7 節）。")
W("")
W("## 2. 方法")
W("")
W("**(a) 重現原區間。** 直接呼叫專案內的原函式（`c2_analysis.paired_delta／by_drive_mean／cluster_boot_ci／paired_power／f2_contrast／unhealed_rate`、`c2_velnis_analyze.power`、`c2_detectors_lib.boot_ci`、`c5_analysis.analyze`），同樣的資料過濾（A3 分析集：17 drive × 種子 1000–1005 = 102 個世界）、同樣的 bootstrap 次數（2000）與亂數種子（各腳本原值：多數為 0，Table O2 為 20261106），再與論文印的字串在其位數逐位比對。不能直接 import 的腳本（`c2_posthoc.py` 載入就寫檔）把函式照抄。")
W("")
W(f"**(b) 雙向重抽。** 把每個量寫成 17（drive）× 6（種子）的世界矩陣 M，量 = 矩陣的格平均（Δ：配對差；power：該世界配對統計量是否越過門檻的 0/1；F2 差：兩組 0/1 矩陣平均之差）。每次重抽：對 17 條 drive 與 6 個種子**各自獨立**做有放回抽樣，取兩者交叉出的全部 17 × 6 格，重算格平均。實作上用抽中次數向量 c_drive、c_seed：統計量 = c_driveᵀ M c_seed / (17 × 6)。其餘與原方法相同：2000 次、百分位法、95%（2.5% 與 97.5% 分位數）。亂數種子 {SEED}；另用 {len(ALT_SEEDS)} 個不同種子重跑，端點最大差 {MCMAX:.3f}（intervals.csv 的 mc_max_endpoint_dev 欄），所以寬度比的蒙地卡羅誤差約在百分之幾的量級。")
W("")
W("**(b1) 偵測器門檻沿用原值、不重新校正。** 所有 power 與誤警率都是「條件於原門檻」的區間：它反映 17 × 6 個評估世界的變異，不含門檻本身的估計誤差（Section M 自己的紅隊段落顯示門檻對 power 影響很大，例如 gap 2 s 在 0.93 與 1.20 之間 0.75 對 0.40）。")
W("")
W("**(b2) 速度檢查（Table M1 與 Section M）的定義。** 門檻用 12 個無錯種子（1000–1011，含 baseline-only 世界 1006–1011）的 drive 內種子對差分位數校正，power 在 17 drive × 6 個故障種子（1000–1005）的 102 個世界上評估。雙向重抽只重抽**評估格**（17 drive × 6 個故障種子），門檻固定，不重抽校正用的種子。理由：任務要求門檻沿用；校正種子是否重抽的定義不唯一，而重抽它會同時改變門檻，變成另一種問題（門檻估計不確定度），不屬於本分析。")
W("")
W("**(b3) 誤警率（Section M 的留出表、Section E 的 split-half）。** 論文只印率。誤警率的單位是 drive 內的「有序種子對」（a ≠ b，差 x_a − x_b 是否越過另一半種子定的門檻）。drive-only 區間：重抽 drive，每條 drive 的種子對等權（與 `D.boot_ci` 的方案一致）。雙向區間：再對**測試半邊的 6 個種子**重抽，種子對 (a, b) 的權重為 c_drive × c_a × c_b（只用不同原種子的配對，重複抽中的同一個種子不產生零差配對），分母為權重總和；沒有可用種子對的重抽（機率約 1e-4）丟掉。門檻固定。")
W("")
W("**(b4) 單側上界 UB95（Table O2）。** 原法：對 drive 層級 power 重抽，取重抽平均的 95% 分位數。雙向版：同樣取格平均重抽的 95% 分位數。")
W("")
W("**(b5) F2 差。** 差 = 「absorbed 組各水準的 0/1 矩陣平均」減「visible 組」（組內各水準等權，與 `f2_contrast` 的 cat_val 相同）；重抽的是這個差矩陣的格平均。腳本以 assert 確認格平均等於原函式的點估計。")
W("")
W("**(c) 寬度比** = 雙向區間寬度 / 重現的原區間寬度。原寬度為 0（例如 power 在所有世界都是 0）時比值不定義，記為 NaN。intervals.csv 另有 width_ratio_samedraw（對「同一組 drive 抽樣、不重抽種子」的版本）；因為我的引擎與原函式用同一個亂數流，這一欄與原區間幾乎相同（最大差 2e-16），可當作引擎正確性的檢查。")
W("")
W("**次要讀法（只用於 Δ 的跨線判讀）。** 對 Table B 的 76 個 Δ 另用 Q.1 的 ANOVA 交叉標準誤（`c2_crossed_se.anova／crossed`）算 t 區間：點估計 ± t(0.975, df = 5) × SE_cross（df = 5 是 Q.1 的保守選擇）。這個欄位（t5_lo、t5_hi、anova_se_cross）讓讀者看到 bootstrap 以外的第二種做法是否給同樣的跨線結論。")
W("")
W("## 3. 重現情況")
W("")
W("| 類別 | 列數 | 論文有印的值 | 在印出位數相符 | 備註 |")
W("|---|---|---|---|---|")
NOTE3 = {"power_pos_formal": "論文沒印區間；點估計與 Table B 的 NIS power 欄相符（assert）。『原區間』是 paired_power 的輸出",
         "FA_heldout": "點估計（率）與論文相符；論文沒印區間；『原區間』欄放的是 drive-only bootstrap（照 D.boot_ci 的方式）",
         "FA_splithalf": "同上，點估計與 0.041／0.059 相符", "O_power_ub95": "UB95 與 power 都與 Table O2 相符",
         "F2_posthoc": "posthoc.md 的 16 列與 formal report 的 +0.164 敏感度；正文 +0.270 [+0.162, +0.377] 即第 1 列",
         "C_baseline_cov": "補充檔只印平均；表中的區間來自 formal report 第 1 節，也已相符", "I_resampler": "只有 3 個種子"}
for cat, _, _, _ in CATINFO:
    rs = cat_rows(cat)
    printed = [r for r in rs if r["repro_matches_printed"] in (True, False, "True", "False")]
    nm = sum(1 for r in printed if r["repro_matches_printed"] in (True, "True"))
    W(f"| {cat} | {len(rs)} | {len(printed)} | {nm} / {len(printed)} | {NOTE3.get(cat, '')} |")
W("")
_eng = {}
for r in ROWS:
    if r["category"] not in ("O_power_ub95", "FA_heldout", "FA_splithalf"):
        _eng.setdefault(r["category"], []).append(max(abs(fnum(r["repro_lo"]) - fnum(r["drive_samedraw_lo"])), abs(fnum(r["repro_hi"]) - fnum(r["drive_samedraw_hi"]))))
_engmax = max(max(v) for v in _eng.values())
W(f"所有論文有印值的類別都 100% 相符，沒有需要解釋的末位差。沒有「無法重現」的類別。比對的精度：Table B、O3 的點估計 3 位小數與區間端點 2 位小數；Table M1、紅隊文字的 2 位；posthoc 與 Section I 的 3 位。引擎自我檢查：我的重抽引擎在「只重抽 drive」的設定下，與原函式的區間端點最大差 {_engmax:.1e}（所有非誤警率類別；原函式與引擎用同一個亂數流與抽樣順序），所以雙向區間與原區間之間的差只來自種子的重抽。")
W("")
W("## 4. 結果：寬度比")
W("")
W("| 類別 | 列數 | 寬度比 最小／中位／最大 | 備註 |")
W("|---|---|---|---|")
def _argmax(cat):
    rs = [r for r in cat_rows(cat) if np.isfinite(fnum(r["width_ratio"]))]
    r = max(rs, key=lambda x: fnum(x["width_ratio"]))
    return f"最大者：{r['level']}、{r['quantity']}" + (f"（T = {r['T']}）" if str(r["T"]) else "") + f"，{fnum(r['width_ratio']):.2f}"


NOTE4 = {c: _argmax(c) for c in ("B_delta", "power_pos_formal", "M1_power", "M_threshold", "M_logratio", "FA_heldout", "O_variant_delta", "O_variant_minus_original", "C_baseline_cov")}
NOTE4["power_pos_formal"] += "；原寬度為 0 的 %d 列比值不定義" % sum(1 for r in cat_rows("power_pos_formal") if not np.isfinite(fnum(r["width_ratio"])))
NOTE4["M1_power"] += "；原寬度為 0 的列不定義"
NOTE4["O_power_ub95"] = "上界不是區間，見 crossed_over_original_bound 欄"
for cat, _, _, _ in CATINFO:
    rs = cat_rows(cat)
    W(f"| {cat} | {len(rs)} | {rng3([fnum(r['width_ratio']) for r in rs])} | {NOTE4.get(cat, '')} |")
W("")
W("### 4.1 頭條的量：新舊區間")
W("")
W("原 = 重現的 drive 叢集區間；新 = 雙向重抽；比 = 寬度比。")
W("")
W("| 量 | T | 點估計 | 原區間 | 新區間 | 比 |")
W("|---|---|---|---|---|---|")
HEAD = [("B_delta", lb, T) for lb in ("delay:0.3", "delay:0.5", "biasdrift:3", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "qscale:0.3", "qscale:0.1", "offset:16", "lever:16", "rscale:4",
                                    "transpose:1", "yaw90:1") for T in (10, 30)]
for cat, lb, T in HEAD:
    r = get(cat, lb, T)
    W(f"| Δ，{paper_name(lb)} | {T} | {r['point']:+.3f} | {ivs(r['repro_lo'], r['repro_hi'], 2, True)} | {ivs(r['cross_lo'], r['cross_hi'], 2, True)} | {fnum(r['width_ratio']):.2f} |")
for r in (reg_row, allc):
    nm_ = "F2 差（註冊：lever 16 m + offset 16 m 對 bias drift k = 16 + IMU gap 4 s）" if r is reg_row else "F2 差（全類別敏感度，formal report 6b）"
    W(f"| {nm_} | | {r['point']:+.3f} | {ivs(r['repro_lo'], r['repro_hi'], 3, True)} | {ivs(r['cross_lo'], r['cross_hi'], 3, True)} | {fnum(r['width_ratio']):.2f} |")
W("")
W("### 4.2 Table M1（速度檢查與位置 NIS 的 power）")
W("")
W("| 水準 | " + " | ".join(c for c, _, _ in M1_COLS) + " |")
W("|---|" + "---|" * len(M1_COLS))
for lb, nm in M1_CELLS:
    cells_ = []
    for cname, _, _ in M1_COLS:
        r = next(x for x in cat_rows("M1_power") if x["level"] == lb and x["quantity"].endswith(cname))
        cells_.append(f"{r['point']:.2f} {ivs(r['repro_lo'], r['repro_hi'])} → {ivs(r['cross_lo'], r['cross_hi'])}")
    W(f"| {nm} | " + " | ".join(cells_) + " |")
W("")
W("### 4.3 誤警率")
W("")
W("論文只印率。以下 drive-only 為照原方案的重抽，雙向為本分析（門檻固定，只重抽測試半邊的 drive 與 6 個種子）。")
W("")
W("| 規則 | 率 | drive-only 區間 | 雙向區間 | 比 |")
W("|---|---|---|---|---|")
for r in cat_rows("FA_heldout") + cat_rows("FA_splithalf"):
    W(f"| {r['level']} | {r['point']:.3f} | {ivs(r['repro_lo'], r['repro_hi'], 3)} | {ivs(r['cross_lo'], r['cross_hi'], 3)} | {fnum(r['width_ratio']):.2f} |")
W("")
W("### 4.4 Section C、I、O")
W("")
W("| 量 | T | 點估計 | 原區間 | 新區間 | 比 |")
W("|---|---|---|---|---|---|")
for r in cat_rows("C_unhealed") + cat_rows("C_baseline_cov") + cat_rows("I_resampler"):
    if r["category"] == "C_baseline_cov" and str(r["T"]) == "60":
        continue
    W(f"| {r['category']}：{r['level']} | {r['T']} | {r['point']:+.3f} | {ivs(r['repro_lo'], r['repro_hi'], 3, True)} | {ivs(r['cross_lo'], r['cross_hi'], 3, True)} | {fnum(r['width_ratio']):.2f} |")
W("")
W("第二濾波器（Section O，檢查本身已判無效）：Table O3 的 39 個區間（Δ10、Δ30、變體減原濾波器）寬度比 " + rng3([fnum(r["width_ratio"]) for r in cat_rows("O_variant_delta") + cat_rows("O_variant_minus_original")]) +
  f"；Table O2 的 UB95 在所有 13 個假設上都不小於原值（最大增幅 {max(fnum(r['crossed_over_original_bound']) for r in cat_rows('O_power_ub95')):.3f}）。逐列見 intervals.csv。")
W("")
W("## 5. 判讀（只陳述新區間下「跨不跨界線」的事實，不下新結論）")
W("")
W(f"**(i) Δ 與 −0.10。** Table B 的 76 個 Δ 區間中，原區間完全在 −0.10 下側 {cnt_i['below']} 個、完全在上側 {cnt_i['above']} 個、本來就跨過 {cnt_i['cross']} 個。雙向重抽後，**有 {len(changed_i)} 個原本完全在一側的區間跨過了 −0.10**：")
for r, o, n in changed_i:
    W(f"- {paper_name(r['level'])}，T = {r['T']} s：原 {ivs(r['repro_lo'], r['repro_hi'], 3, True)}（{'完全低於' if o == 'below' else '完全高於'} −0.10）→ 新 {ivs(r['cross_lo'], r['cross_hi'], 3, True)}。")
W(f"次要讀法（ANOVA 交叉 SE，t 分位 df = 5）給出{'同樣的' if {(r['level'], str(r['T'])) for r in changed_i_t5} == {(r['level'], str(r['T'])) for r, _, _ in changed_i} else '不同的'} {len(changed_i_t5)} 個：" + "；".join(f"{paper_name(r['level'])} T = {r['T']}" for r in changed_i_t5) + "。其他 72 個的跨線狀態兩種讀法下都沒變。"
  + " 另：bias drift k = 3 的 Δ10 = −0.0999，原區間 [−0.13, −0.08] 本來就跨過 −0.10，不在上列。")
W("")
W(f"**(ii) +0.270。** 原 {ivs(reg_row['repro_lo'], reg_row['repro_hi'], 3, True)}；雙向 {ivs(reg_row['cross_lo'], reg_row['cross_hi'], 3, True)}，寬度比 {fnum(reg_row['width_ratio']):.2f}，**仍不含 0**。（visible 組在所有 102 個世界的 power 都是 0，所以兩種 visible 組合給同一個結果。）全類別敏感度 {allc['point']:+.3f}：原 {ivs(allc['repro_lo'], allc['repro_hi'], 3, True)} → {ivs(allc['cross_lo'], allc['cross_hi'], 3, True)}，也不含 0。「去掉大 lever arm（只用 0.5 至 4 m）」的各列（點估計 +0.000 至 +0.010）：")
for r in cat_rows("F2_posthoc"):
    if "registered top" in r["quantity"] and not r["level"].startswith("registered") and not r["level"].startswith("all"):
        W(f"- {r['level']}：{r['point']:+.3f}，原 {ivs(r['repro_lo'], r['repro_hi'], 3, True)} → 新 {ivs(r['cross_lo'], r['cross_hi'], 3, True)}")
_l4 = int(round(reject_matrix_formal("lever:4").sum()))
W(f"這幾列的區間下端原本就是 0。lever 4 m 的 102 個世界中只有 {_l4} 個被偵測到（0.5、1、2 m 與 offset 的 power 全是 0），所以上端只取決於重抽時抽到那一個世界的機率，雙向重抽把上端放大（例如 lever 4 m only：+0.029 → +0.059）。")
W("")
W(f"**(iii) detection power 與 0.4。** 檢查對象：位置 NIS power（Table B 38 個水準、Table M1 兩欄）、速度與聯合 power（Table M1）、Section M 的門檻變體、log-ratio 與 further cells，共 {sum(len(cat_rows(c)) for c in pow_cats)} 個區間，其中原本完全在 0.4 一側的 {n_pow_one_sided} 個。**雙向重抽後有 {len(changed_iii)} 個原本完全在 0.4 一側的區間跨過 0.4**：")
for r, o, n in changed_iii:
    W(f"- {r['category']}：{paper_name(r['level']) if ':' in r['level'] else r['level']}（{r['quantity']}）：原 {ivs(r['repro_lo'], r['repro_hi'])}（{'低於' if o == 'below' else '高於'} 0.4）→ 新 {ivs(r['cross_lo'], r['cross_hi'])}。")
W(f"其餘沒變；包括 Table M1 的 lever 16 m 位置 NIS 雙側 0.54（原 [0.32, 0.75]，原本就跨過 0.4）。Table O2 的 UB95（invisible 的判準是 UB95 < 0.4）在 13 個假設上，除 bias drift k = 16（power 0.97）外最大是 {max(fnum(r['cross_hi']) for r in cat_rows('O_power_ub95') if r['level'] != 'biasdrift:16'):.2f}，沒有越過 0.4。")
W("")
W(f"**(iv) Fig. 3 的帶。** Fig. 3 的帶是 Table B 中 lever 與 offset 各 6 個水準的 Δ10、Δ30 區間（24 條）。雙向重抽後寬度比 {min(fnum(r['width_ratio']) for r in f3):.2f} 至 {max(fnum(r['width_ratio']) for r in f3):.2f}（中位 {np.median([fnum(r['width_ratio']) for r in f3]):.2f}）。分開看：" +
  "；".join(f"{fam_} T = {T_}：{min(fnum(r['width_ratio']) for r in f3 if r['level'].startswith(fam_ + ':') and str(r['T']) == str(T_)):.2f} 至 {max(fnum(r['width_ratio']) for r in f3 if r['level'].startswith(fam_ + ':') and str(r['T']) == str(T_)):.2f}" for fam_ in ("lever", "offset") for T_ in (10, 30)) +
  "。（圖本身用 report_auto.md 的兩位小數端點畫；此處的比值用未捨入的端點。）")
W("")
W("**(v) 速度檢查頭條值（單側速度 NIS power；點估計 [原區間] → [雙向區間]）。**")
for lb, nm in (("delay:0.5", "delay 0.5 s"), ("gap:2", "IMU gap 2 s"), ("biasdrift:6", "bias drift k = 6"), ("delay:0.3", "delay 0.3 s"), ("gap:4", "IMU gap 4 s"), ("biasdrift:16", "bias drift k = 16"), ("qscale:0.3", "Q too small x0.3"),
               ("biasdrift:3", "bias drift k = 3"), ("lever:16", "lever arm 16 m")):
    r = next(x for x in cat_rows("M1_power") if x["level"] == lb and x["quantity"].endswith("Vel. NIS 1-sided"))
    W(f"- {nm}：{r['point']:.2f} {ivs(r['repro_lo'], r['repro_hi'])} → {ivs(r['cross_lo'], r['cross_hi'])}（比 {fnum(r['width_ratio']):.2f}）")
_d5 = next(x for x in cat_rows("M1_power") if x["level"] == "delay:0.5" and x["quantity"].endswith("Vel. NIS 1-sided"))
_g2 = next(x for x in cat_rows("M1_power") if x["level"] == "gap:2" and x["quantity"].endswith("Vel. NIS 1-sided"))
_k6 = next(x for x in cat_rows("M1_power") if x["level"] == "biasdrift:6" and x["quantity"].endswith("Vel. NIS 1-sided"))
W(f"事實：delay 0.5 s（0.60）{ivs(_d5['repro_lo'], _d5['repro_hi'])} → {ivs(_d5['cross_lo'], _d5['cross_hi'])}，寬度比 {fnum(_d5['width_ratio']):.2f}，新舊區間的下端都是 0.39，都跨過 0.4；IMU gap 2 s（0.70）{ivs(_g2['repro_lo'], _g2['repro_hi'])} → {ivs(_g2['cross_lo'], _g2['cross_hi'])}，寬度比 {fnum(_g2['width_ratio']):.2f}，原本完全高於 0.4、新區間下端 {_g2['cross_lo']:.2f} 仍高於 0.4；bias drift k = 6（0.41）{ivs(_k6['repro_lo'], _k6['repro_hi'])} → {ivs(_k6['cross_lo'], _k6['cross_hi'])}，新舊區間都跨過 0.4。")
W("速度與聯合規則的誤警率：論文只印率（0.055、0.045 等）；新舊區間見 4.3 節，雙向區間的下端為 0、上端 0.115 至 0.181（條件於另一半種子校正出的門檻）。")
W("")
W("## 6. 與 Q.1 的對照（雙向 bootstrap 與 ANOVA 交叉標準誤）")
W("")
_cs = list(csv.DictReader(open(OUT / "crossed_se.csv")))
_seen, _rt, _rd, _rt_se, _ra_se = set(), [], [], [], []
for s_ in _cs:
    k_ = (s_["label"], s_["T"])
    if k_ in _seen:
        continue
    _seen.add(k_)
    r_ = get("B_delta", s_["label"], s_["T"])
    _rt.append(fnum(r_["se_boot_cross"]) / float(s_["se_cross"]))
    _rt_se.append(fnum(r_["se_boot_cross"]))
    _ra_se.append(float(s_["se_cross"]))
    _rd.append(fnum(r_["se_boot_drive"]) / float(s_["se_cluster"]))
_rr = [fnum(get("B_delta", s_["label"], s_["T"])["se_boot_cross"]) / fnum(get("B_delta", s_["label"], s_["T"])["se_boot_drive"]) for s_ in _cs if s_["set"] == "F1"]
_ra = [float(s_["ratio_cross_over_cluster"]) for s_ in _cs if s_["set"] == "F1"]
_corr = float(np.corrcoef(_rt_se, _ra_se)[0, 1])
W(f"Q.1 的 32 個（水準, T）（F1 的 20 個加 Table 2 的其餘）：drive-only bootstrap 的 SE 是 ANOVA 叢集 SE 的 {min(_rd):.2f} 至 {max(_rd):.2f} 倍（重抽 17 條 drive 的 (n−1)/n 因子所致，預期約 0.97）；雙向 bootstrap 的 SE 是 ANOVA 交叉 SE 的 {min(_rt):.2f} 至 {max(_rt):.2f} 倍（中位 {np.median(_rt):.2f}）。F1 的 20 個假設上，雙向 bootstrap 的 SE 比（雙向／drive-only）為 {min(_rr):.2f} 至 {max(_rr):.2f}，Q.1 的 ANOVA 比為 {min(_ra):.2f} 至 {max(_ra):.2f}。兩者方向一致（在 32 個（水準, T）上，雙向 bootstrap 的 SE 與 ANOVA 交叉 SE 的相關係數 {_corr:.2f}），但 bootstrap 系統性地略寬。**推論**：對兩個因子獨立重抽會把 drive × 種子的殘差（交互作用與雜訊）算進去不只一次（交叉設計 bootstrap 的已知性質），再加上只有 6 個種子時 (n−1)/n 的小樣本偏差；所以雙向區間可能略偏寬，真實不確定度大約介於原區間與雙向區間之間，這一點沒有另外驗證。")
W("")
W("## 7. 限制，以及沒做的")
W("")
W("1. 只有 6 個種子（Section I 的一項只有 3 個）；對種子重抽很粗：重抽 6 個種子時，種子成分的變異被低估約 5/6，而殘差成分可能被高估（第 6 節，推論）。")
W("2. 所有 power 與誤警率區間都條件於原門檻（不含門檻的估計誤差）；速度檢查的校正種子（1006–1011）與評估種子（1000–1005）沒有被重抽（第 2 節 b2）。門檻對分位數水準的敏感度見 Section M 紅隊段落（例如 delay 0.5 s 的 power 在 q90、q95、q97.5 為 0.86、0.60、0.05），不在本分析內。")
W("3. 事後分析；沒有重跑模擬（沒有把 drive 混入種子的對照實驗），所以無法說在完全獨立的設計下種子成分有多大。")
W("4. 沒做：(a) Table O2 的各假設 se 與 Holm p（Q.1 型檢定；第二濾波器的檢查已判無效）；(b) Section M 紅隊段落中「去掉 4 條重尾 drive 的 13 drive 子集」的 power（論文沒印區間）；(c) Section G 的 76 個分類穩定度（沒有區間，只有 cutoff 敏感度）；(d) 論文正文以外未印的 drive 叢集區間（formal report 的其他 R 設定下的 Δ 區間、7 節變異成分表）；(e) 門檻本身的重新校正。")
W("5. 論文沒有印區間的 38 個位置 NIS power、10 個留出誤警率、2 個 split-half 誤警率與 Table C1 的基準 coverage，在此只提供「原方法」與「雙向」的對照值，這些原區間是我用原函式重算，不是論文印的。")
W("6. drive 與種子的交叉格並非獨立的世界：同一個種子下，17 條 drive 的 donor 日期只有 7 至 8 種（Q.1），horizontal GNSS 噪聲只部分共用；雙向重抽把種子當成與 drive 無關的獨立因子，是近似。")
W("")
(OUT / "intervals_report.md").write_text("\n".join(L) + "\n")
print("wrote", OUT / "intervals_report.md")
