"""R2 analysis (analysis side): every statistic and every mechanical verdict of research/phase3/stage6/R2_DESIGN.md s3-s6.

Pre-registered, frozen BEFORE any R2 output exists.  The analysis is mechanical: no function here chooses a threshold, a level list or a parameter from data;
every constant below is written in the design and tagged with its section.  Where the design is ambiguous the choice made here is listed in
research/phase3/stage6/R2_IMPL_NOTES_analysis.md (section "ambiguities"); nothing is tuned toward a result.

Layout:  1 constants | 2 generic statistics | 3 run index and vectors | 4 effect size d and bootstraps | 5 detectors (unpaired / paired / power)
         6 sequence detectors (CUSUM, windows, X1) | 7 per-run features from the series, self-consistency | 8 Joerger-Pervan statistic | 9 mechanism
         10 forks (T growth) | 11 gates and hypotheses | 12 sanitising helpers.
Re-uses the frozen C2 statistics (coast.c2_analysis: Holm, break test, seed-pair threshold convention, f2_contrast)."""
import math
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy import stats as _st

from . import c2_analysis as an
from .c2 import FAULT_GRID, KEEP_T

# =============================================================================================== 1. constants (design section in brackets)
R2_TAG = 20261127                                   # [2.2] SeedSequence tag of the simulation side (only recorded here)
BOOT_SEED = 20261127                                # [3.4]
BOOT_B = 10_000                                     # [3.4] bootstrap replicates
FAULT_SEEDS = tuple(range(3003, 3009))              # [2.2] 6 fault-world seeds (17 x 6 = 102 worlds)
CAL_SEEDS = tuple(range(3009, 3025))                # [2.2, 4.0] calibration group (baseline-only worlds)
VAL_SEEDS = tuple(range(3025, 3041))                # [2.2, 4.0] validation group
RUN1_RECIPE_SEEDS = FAULT_SEEDS + CAL_SEEDS[:6]     # [4.2] "run 1 recipe": fault-world baselines 3003-3008 + calibration seeds 3009-3014 (12 seeds)
N_FAULT_WORLDS, N_BASE_WORLDS = 102, 544            # [6.1 V0]
N_DRIVES = 17
N_CELLS_FAULT_WORLD, N_CELLS_BASE_WORLD = 100, 6    # [2.3, 6.1 V0]

ALPHA_TWO = 0.05                                    # [4.1] detector a: 2.5 % / 97.5 %;  one-sided 5 %
ALPHA_NOMINAL10 = 0.10                              # [4.0 item 7] nominal-10 % thresholds (5 % / 95 %)
EQUIV_BOUND = 0.2                                   # [3.5] "small relative to run-to-run variation": d interval inside [-0.2, +0.2] (end points included)
SEEN = 0.4                                          # [4.0 item 6] seen if power point >= 0.4; invisible if one-sided 95 % upper bound < 0.4
V4_BAND = (0.02, 0.10)                              # [4.0 item 4] false-alarm validity band, end points included
V3_COV30 = (0.70, 0.99); V3_NIS = (0.3, 3.0); V3_INIT = (0.95, 1.00)       # [6.1 V3]
P9_COV30 = (0.88, 0.96); P9_NIS = (1.1, 1.45)       # [6.4 P9]
V5_D_LOWER = 0.2; V5_POWER = 0.8                    # [6.1 V5, 3.5, 4.1]
HARM = -0.10                                        # [3.1] harm iff Delta_T <= -0.10; H0 mean Delta >= -0.10
ALPHA_FWER = 0.05                                   # [3.1] Holm alpha
MIN_DELTA_D = 0.05                                  # [6.2 H8, H9] minimum |delta d| to count a vote
KAPPA_GRID = (0.01, 0.02, 0.05, 0.1, 0.25)          # [4.3] kappa = c * sigma0
KAPPA_MAIN = 0.02
WIN_GRID = (30, 60, 300)                            # [4.3] window length N (updates)
WIN_MAIN = 60
SEQ_Q = 0.95                                        # [4.3] threshold: 95th percentile of the run-level statistic of the calibration group
X1_T_ON, X1_RAMP = 800.0, 60.0                      # [2.3] biasdrift_late: on at t0 + 800 s, ramp 60 s -> monitoring segment t >= t0 + 860
X1_MIN_REF = 120                                    # [4.4, 2.3] reference segment needs >= 120 accepted updates
X1_GATE_POWER = 0.8                                 # [4.4] speed-NIS c4a power at k=16 must be >= 0.8
N_SEQ_MIN_FULL = 4                                  # [4.3] n_seq >= 4 -> "sequence detects"
TR_RP_EN_CAL = 3.38019368                           # [2.4] documentation / plausibility value only: tr(R_p)_EN of the R table at rv = 1 (c2.load_R: 1.64376566 + 1.73642802).  NO computation uses it:
TR_RP_EN_TOL = 1e-6                                 # every run carries its own `trRp_EN` (rv already multiplied in); a record whose trRp_EN / rv differs from TR_RP_EN_CAL by more than this is an error
R_TABLE_PATH = "runs/r_est_20261024/R_table.csv"    # [2.1] the frozen R table: the single source of the J^EN / J^full weights (same file and function `c2.load_R` as the simulation)
MECH_TOL_FLOOR, MECH_TOL_REL = 0.1, 0.25            # [5.4] tol = max(0.1 sigma_ref, 0.25 |obs|)
MECH_ASINH_C = 0.03                                 # [5.4] asinh scale constant
MECH_MIN_STAR = 4                                   # [6.2 H6] M* needs >= 4 levels, else "no discrimination"
MECH_FRAC = 0.80                                    # [6.2 H6] 80 % agreement within M*
MECH_MR_MIN = 3                                     # [6.2 H6] M-R: >= 3 of the 4 rscale levels as expected
H1_RUN1_REJECTED = (("lever:16", 10), ("offset:16", 10), ("rscale:4", 10), ("biasdrift:16", 10), ("gap:4", 10),
                    ("rscale:4", 30), ("biasdrift:16", 30), ("gap:4", 30))              # [6.2 H1]
H1_MIN_REPRO = 7
H2_LEVELS = ("biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "qscale:0.1", "qscale:0.3", "delay:0.5")   # [6.2 H2]
H2_FAMILIES = {"bias drift": ("biasdrift:6", "biasdrift:16"), "IMU gap": ("gap:2", "gap:4"), "Q too small": ("qscale:0.1", "qscale:0.3"), "delay": ("delay:0.5",)}
H3_RUN1 = {"lever:16": 0.54, "rscale:4": 1.00, "delay:0.3": 0.00, "delay:0.5": 0.00, "biasdrift:3": 0.00, "biasdrift:6": 0.00, "biasdrift:16": 0.00,
           "gap:2": 0.00, "gap:4": 0.00, "qscale:0.3": 0.00, "qscale:0.1": 0.07, "offset:16": 0.00}      # [6.2 H3] Table 4 (run 1); only the side of SEEN is decisive
H3_MIN_SAME = 11
H5_RUN1 = {"delay:0.5": 0.64, "gap:2": 0.77, "gap:4": 0.99, "biasdrift:16": 0.99, "qscale:0.3": 0.98, "qscale:0.1": 0.99,
           "biasdrift:6": 0.15, "delay:0.3": 0.14, "biasdrift:3": 0.02, "offset:16": 0.00, "lever:16": 0.02}   # [6.2 H5] run 1, 6-seed thresholds
H5_MIN_SAME = 9
H8_LEVELS = ("delay:0.5", "biasdrift:16", "gap:4", "qscale:0.3", "qscale:0.1")          # [6.2 H8]
H8_MIN_VOTES = 4
H9_MIN_VOTES = 5
P1_MIN = 6; P6_MIN = 12
P6_RUN1_STABLE_HI = (("delay:0.5", 10), ("qscale:0.1", 10), ("qscale:0.3", 10), ("biasdrift:6", 10), ("biasdrift:16", 10), ("gap:2", 10), ("gap:4", 10),
                     ("delay:0.5", 30), ("qscale:0.1", 30), ("qscale:0.3", 30), ("biasdrift:3", 30), ("biasdrift:6", 30), ("biasdrift:16", 30), ("gap:2", 30), ("gap:4", 30))
TABLE_TR_LEVELS = ("delay:0.5", "biasdrift:16", "gap:4", "qscale:0.3", "qscale:0.1", "lever:16", "rscale:4")   # [3.7]
POS_CONTROL_D = ("rscale:1.5", "rscale:2.5", "rscale:4", "lever:8", "lever:16")        # [3.5, 6.1 V5]
POS_CONTROL_A = ("rscale:1.5", "rscale:4")                                              # [4.1, 6.1 V5]
RFIX_RV = 0.55                                      # [2.3]

# [3.4] bootstrap level numbers: FAULT_GRID iteration order, then the R2 additions
LEVEL_ORDER = [f"{c}:{v:g}" for c, (_, vals) in FAULT_GRID.items() for v in vals] + ["delay:0.001", "biasdrift_late:6", "biasdrift_late:16"]
LEVEL_NO = {lb: i for i, lb in enumerate(LEVEL_ORDER)}
GRID_LEVELS = LEVEL_ORDER[:38]
# [3.4] "hypothesis number" of the bootstrap seed.  The design names H1..H9 only; the numbers for the other analyses are an implementation choice (notes).
HYP_NO = dict(d_table=0, H1=1, H2=2, H3=3, H4=4, H5=5, H6=6, H7=7, H8=8, H9=9, det_a=10, det_b=11, det_d=12, seq=13, mech=14, X1=15, denoms=16, P=17)
CLASS_OF = {lb: lb.split(":")[0] for lb in LEVEL_ORDER}
TOP_LEVELS = [f"{c}:{v[1][-1]:g}" for c, v in FAULT_GRID.items()]                      # [6.2 H1] top level of each of the 10 classes

# [5.5] mechanism sets
SET_FIT1 = ("delay:0.1", "delay:0.2", "delay:0.3", "delay:0.5", "biasdrift:1", "biasdrift:3", "biasdrift:6", "biasdrift:16",
            "gap:0.5", "gap:1", "gap:2", "gap:4", "lever:0.5", "lever:1", "lever:2")                         # fit group, Pred-1 (15)
SET_FAIL1 = ("rscale:0.5", "rscale:1.5", "rscale:2.5", "rscale:4", "colorR:5", "colorR:15", "colorR:45", "colorR:120", "qscale:0.1", "qscale:10")   # (10)
SET_NOEXP1 = ("lever:4", "lever:8", "lever:16", "transpose:1", "yaw90:1", "qscale:0.3", "qscale:3")           # (7)
SET_STRUCT = tuple(f"offset:{v:g}" for v in FAULT_GRID["offset"][1])                                          # (6)
SET_FIT2 = SET_FIT1 + ("qscale:0.1", "qscale:0.3", "qscale:3", "qscale:10")                                   # Pred-2 fit group (19)
SET_FAIL2 = ("rscale:0.5", "rscale:1.5", "rscale:2.5", "rscale:4", "colorR:5", "colorR:15", "colorR:45", "colorR:120")    # (8)
SET_NOEXP2 = ("lever:4", "lever:8", "lever:16", "transpose:1", "yaw90:1")                                       # (5)
PREDR_EXPECT_AGREE = {"rscale:0.5": True, "rscale:1.5": True, "rscale:2.5": False, "rscale:4": False}          # [5.5]
RSCALE_LEVELS = tuple(PREDR_EXPECT_AGREE)

# [6.4 P4] categories of C2_DESIGN s3 (frozen, same as c2.FAULT_GRID)
CAT_OF = {cls: v[0] for cls, v in FAULT_GRID.items()}

SERIES_COLS = ("nis_pos", "nis_vel", "nu_E", "nu_N", "nu_U", "S_EE", "S_NN", "S_EN", "S_UU", "nuv_E", "nuv_N", "Sv_EE", "Sv_NN", "Sv_EN",
               "rpos_E", "rpos_N", "rpos_U", "rvel_E", "rvel_N", "ep_E", "ep_N", "shift_E", "shift_N", "vf_E", "vf_N",
               "ba_x", "ba_y", "ba_z", "bg_x", "bg_y", "bg_z", "chib")                                      # [2.4 (a)] order of the 32 float32 columns
FORK_EXTRA_COLS = ("t_abs",) + tuple(f"trP{T}" for T in KEEP_T)                                             # [2.4 (b)]
T_ABS_TOL = 0.002                                   # [2.4 (b)] nearest-neighbour fork pairing tolerance, s


_RCAL_CACHE = {}


def rcal_values(path=None):
    """R of the filter at rv = 1 exactly as the simulation reads it (c2.load_R on the frozen R table): dict(pos=(E, N, U variances), vel=(E, N variances)).  Used only for the descriptive
    J^EN / J^full weights; rho and D use the per-run `trRp_EN`."""
    from pathlib import Path
    from . import c2 as _c2
    key = str(path or R_TABLE_PATH)
    if key not in _RCAL_CACHE:
        pth = Path(path) if path else Path(__file__).resolve().parents[2] / R_TABLE_PATH
        _RCAL_CACHE[key] = _c2.load_R(str(pth))
    return _RCAL_CACHE[key]


def window_of(label):
    """[3.2, 2.3] detector window of a level: `bias` for the biasdrift class, `init` for everything else (incl. biasdrift_late)."""
    return "bias" if label.split(":")[0] == "biasdrift" else "init"


def _f(x):
    return float(x) if x is not None else float("nan")


def num(x):
    """Plain float (nan allowed)."""
    return float("nan") if x is None else float(x)


# =============================================================================================== 2. generic statistics
def quantile_thresholds(x, alpha=ALPHA_TWO):
    """[4.0 item 3] empirical thresholds of a vector (numpy default linear interpolation): two-sided [lo, hi] = alpha/2 and 1-alpha/2, one-sided up/dn = 1-alpha / alpha.
    Same convention as c2_analysis._thr_from.  Non-finite values are dropped."""
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2:
        return dict(n=int(len(x)), up=np.nan, dn=np.nan, lo=np.nan, hi=np.nan, med=np.nan, sd=np.nan)
    return dict(n=int(len(x)), up=float(np.quantile(x, 1 - alpha)), dn=float(np.quantile(x, alpha)), lo=float(np.quantile(x, alpha / 2)),
                hi=float(np.quantile(x, 1 - alpha / 2)), med=float(np.median(x)), sd=float(x.std(ddof=1)))


def rejects(x, thr, mode):
    """True where x is beyond the threshold: mode 'up' (x > up), 'dn' (x < dn), 'two' (x < lo or x > hi).  NaN never rejects.  Array or scalar."""
    x = np.asarray(x, float)
    ok = np.isfinite(x)
    with np.errstate(invalid="ignore"):
        if mode == "up":
            r = x > thr["up"]
        elif mode == "dn":
            r = x < thr["dn"]
        elif mode == "two":
            r = (x < thr["lo"]) | (x > thr["hi"])
        else:
            raise ValueError(mode)
    return r & ok


def holm(p, alpha=ALPHA_FWER):
    """[3.1] Holm step-down (c2_analysis.holm).  Returns (adjusted p, reject flags)."""
    return an.holm(p, alpha)


def one_sided_t(dmeans, drop=-HARM):
    """[3.1] H0 mean(d) >= -drop vs H1 mean(d) < -drop over drive means (df = n - 1).  (mean, se, t, p) = c2_analysis.break_test."""
    return an.break_test(dmeans, drop)


def in_closed_interval(lo, hi, bound=EQUIV_BOUND):
    """[3.5] equivalence: the whole interval inside [-bound, +bound], end points included."""
    return bool(np.isfinite(lo) and np.isfinite(hi) and lo >= -bound - 1e-12 and hi <= bound + 1e-12)


def v4_pass(rate, band=V4_BAND):
    """[4.0 item 4] false-alarm rate in [0.02, 0.10], end points included (1e-12 slack for float representation)."""
    return bool(np.isfinite(rate) and band[0] - 1e-12 <= rate <= band[1] + 1e-12)


def seen_side(power):
    """[4.0 item 6] point estimate >= 0.4 -> 'seen'."""
    return bool(np.isfinite(power) and power >= SEEN)


def invisible(ub):
    """[4.0 item 6] one-sided 95 % upper bound < 0.4 -> 'invisible'; exactly 0.4 belongs to the seen side."""
    return bool(np.isfinite(ub) and ub < SEEN)


def count_matrix(idx, n):
    """Bootstrap index matrix (B, k) -> counts (B, n): how often each cluster is drawn."""
    idx = np.asarray(idx)
    M = np.zeros((idx.shape[0], n), dtype=np.int32)
    rows = np.repeat(np.arange(idx.shape[0]), idx.shape[1])
    np.add.at(M, (rows, idx.ravel()), 1)
    return M


def boot_idx(hyp, level, nclusters, B=BOOT_B):
    """[3.4] drive-cluster resample indices: default_rng([BOOT_SEED, hypothesis no., level no.]).integers(0, nclusters, (B, nclusters))."""
    return np.random.default_rng([BOOT_SEED, int(hyp), int(level)]).integers(0, nclusters, (B, nclusters))


def weighted_quantiles(x, W, qs, block=400):
    """Quantiles (numpy 'linear' convention) of the multiset in which element j of x is repeated W[b, j] times (integer weights), for every replicate b.
    x (n,), W (B, n) integer, qs sequence of fractions -> (B, len(qs)).  Replicates with total weight 0 give NaN.  [3.4/4.0 item 5: thresholds re-calibrated on each resample]"""
    x = np.asarray(x, float); order = np.argsort(x, kind="stable"); xs = x[order]
    out = np.full((W.shape[0], len(qs)), np.nan)
    for b0 in range(0, W.shape[0], block):
        Wb = W[b0:b0 + block][:, order]; cum = np.cumsum(Wb, axis=1, dtype=np.int64); N = cum[:, -1]
        okb = N > 0
        for j, q in enumerate(qs):
            h = (np.maximum(N, 1) - 1) * q; k0 = np.floor(h).astype(np.int64); frac = h - k0; k1 = np.minimum(k0 + 1, np.maximum(N, 1) - 1)
            i0 = np.minimum((cum <= k0[:, None]).sum(1), len(xs) - 1); i1 = np.minimum((cum <= k1[:, None]).sum(1), len(xs) - 1)
            v = xs[i0] + frac * (xs[i1] - xs[i0]); v[~okb] = np.nan
            out[b0:b0 + block, j] = v
    return out


# =============================================================================================== 3. run index and vectors
@dataclass
class Vec:
    """Run-level values with cluster labels: d = drive index, s = seed, g = donor-date index, x = value."""
    d: np.ndarray
    s: np.ndarray
    g: np.ndarray
    x: np.ndarray

    def __len__(self):
        return len(self.x)

    def sub(self, mask):
        return Vec(self.d[mask], self.s[mask], self.g[mask], self.x[mask])


def empty_vec():
    return Vec(np.zeros(0, int), np.zeros(0, int), np.zeros(0, int), np.zeros(0, float))


def getter(name, win="init"):
    """Accessor of a run-level scalar.  Runs are dicts: r['x'][win][name] (nis, nisv, j_en, j_full), r['mech'][win][name], r['det'][win][name]; 'logrv' = log(rv)."""
    if name == "logrv":
        return lambda r: math.log(r["rv"]) if r.get("rv") and r["rv"] > 0 else float("nan")
    if name.startswith("det:"):
        k = name[4:]
        return lambda r: _f(r.get("det", {}).get(win, {}).get(k))
    if name.startswith("mech:"):
        k = name[5:]
        return lambda r: _f(r.get("mech", {}).get(win, {}).get(k))
    if name == "rho":
        return lambda r: _f(r.get("mech", {}).get("rho"))
    return lambda r: _f(r.get("x", {}).get(win, {}).get(name))


class RunIndex:
    """Index of run records.  A run record is a dict with at least: drive, seed, label, setting, donor, rv, failed (bool), accepted (init gate), cov {T: v}, x, (mech, det, seq, fork).
    A3 ([2.1] / C2_DESIGN s10): only worlds whose same-world fault-free baseline passed the frozen init gate are analysed (base@cal of that world).
    `cfg` maps group names to seed tuples: {'fault': ..., 'cal': ..., 'val': ...} (tests / run-1 re-analysis override the registered seeds)."""

    def __init__(self, runs, cfg=None, a3_setting="cal"):
        self.cfg = dict(fault=FAULT_SEEDS, cal=CAL_SEEDS, val=VAL_SEEDS) if cfg is None else {k: tuple(v) for k, v in cfg.items()}
        union = set().union(*[set(v) for v in self.cfg.values()])
        runs = [r for r in runs if r["seed"] in union]          # runs of seeds outside the registered groups (e.g. the smoke seed 5001) belong to no analysis [2.2]
        self.runs = runs
        self.rec = {}
        for r in runs:
            self.rec[(r["label"], r["setting"], r["drive"], r["seed"])] = r
        self.drives = sorted({r["drive"] for r in runs}); self.di = {d: i for i, d in enumerate(self.drives)}
        self.dates = sorted({r["donor"] for r in runs if r.get("donor")}); self.gi = {g: i for i, g in enumerate(self.dates)}
        self.A3 = {(r["drive"], r["seed"]) for r in runs if r["label"] == "base" and r["setting"] == a3_setting and not r.get("failed") and r.get("accepted")}
        self.n_worlds_total = len({(r["drive"], r["seed"]) for r in runs})
        self._seedset = {k: set(v) for k, v in self.cfg.items()}
        self._seedset["all"] = set().union(*self._seedset.values()) if self._seedset else set()

    @property
    def nD(self):
        return len(self.drives)

    @property
    def nG(self):
        return len(self.dates)

    def group_of(self, seed):
        for k in ("fault", "cal", "val"):
            if seed in self._seedset.get(k, ()):
                return k
        return None

    def runs_of(self, label, setting, group="fault", a3=True, include_failed=False):
        """Runs of a level.  `group` is 'fault' / 'cal' / 'val' / 'all' or an explicit collection of seeds."""
        seeds = self._seedset[group] if isinstance(group, str) else set(group)
        out = []
        for (lb, st, d, s), r in self.rec.items():
            if lb != label or st != setting or s not in seeds:
                continue
            if a3 and (d, s) not in self.A3:
                continue
            if r.get("failed") and not include_failed:
                continue
            out.append(r)
        out.sort(key=lambda r: (r["drive"], r["seed"]))
        return out

    def n_failed(self, label, setting, group="fault"):
        """[3.2] number of A3 worlds in which this cell failed the init gate (not in numerators / powers; reported)."""
        seeds = self._seedset[group] if isinstance(group, str) else set(group)
        return sum(1 for (lb, st, d, s), r in self.rec.items() if lb == label and st == setting and s in seeds and (d, s) in self.A3 and r.get("failed"))

    def _mk(self, rs, vals):
        if not len(rs):
            return empty_vec()
        v = np.asarray(vals, float); ok = np.isfinite(v)
        rs = [r for r, o in zip(rs, ok) if o]
        return Vec(np.array([self.di[r["drive"]] for r in rs], int), np.array([r["seed"] for r in rs], int),
                   np.array([self.gi.get(r.get("donor"), -1) for r in rs], int), v[ok])

    def vec(self, label, setting, group, name, win=None):
        win = win or window_of(label); g = getter(name, win)
        rs = self.runs_of(label, setting, group)
        return self._mk(rs, [g(r) for r in rs])

    def paired(self, label, setting, group, name, win=None, base_label="base"):
        """[3.2] x(fault) - x(same-world baseline of the same R setting), both in the fault level's window; worlds where either is missing / failed / non-finite are dropped."""
        win = win or window_of(label); g = getter(name, win)
        rs, vals = [], []
        for r in self.runs_of(label, setting, group):
            b = self.rec.get((base_label, setting, r["drive"], r["seed"]))
            if b is None or b.get("failed"):
                continue
            rs.append(r); vals.append(g(r) - g(b))
        return self._mk(rs, vals)

    def delta_cov(self, label, setting, T, group="fault", cov_key="cov"):
        """[3.1] cov_T(fault) - cov_T(same-world baseline); dict drive -> list (c2_analysis.paired_delta)."""
        out = defaultdict(list)
        for r in self.runs_of(label, setting, group):
            b = self.rec.get(("base", setting, r["drive"], r["seed"]))
            if b is None or b.get("failed"):
                continue
            cv = (r.get(cov_key) or {}).get(T, (r.get(cov_key) or {}).get(str(T), np.nan)); cb = (b.get(cov_key) or {}).get(T, (b.get(cov_key) or {}).get(str(T), np.nan))
            if np.isfinite(cv) and np.isfinite(cb):
                out[r["drive"]].append(cv - cb)
        return out


def drive_mean_vec(vec, nD):
    """(per-drive mean with NaN where no run, per-drive run count)."""
    n = np.bincount(vec.d, minlength=nD).astype(float)
    s = np.bincount(vec.d, weights=vec.x, minlength=nD)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = np.where(n > 0, s / np.where(n > 0, n, 1), np.nan)
    return m, n


def mean_of_drive_means(vec, nD):
    m, _ = drive_mean_vec(vec, nD)
    return float(np.nanmean(m)) if np.isfinite(m).any() else float("nan")


def delta_drive_means(dd):
    """dict drive -> list  ->  array of drive means in sorted drive order (c2_analysis.by_drive_mean)."""
    if not dd:
        return np.array([np.nan])
    return an.by_drive_mean(dd)[0]


# =============================================================================================== 4. effect size d and the bootstraps
def sd_ddof1(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(x.std(ddof=1)) if len(x) > 1 else float("nan")


def within_donor_sd(x, g):
    """[3.3 D2] pooled within-donor-date SD: sqrt(SSW / (N - number of dates present))."""
    x = np.asarray(x, float); g = np.asarray(g); ok = np.isfinite(x) & (g >= 0); x, g = x[ok], g[ok]
    ssw, G = 0.0, 0
    for k in np.unique(g):
        v = x[g == k]; ssw += float(((v - v.mean()) ** 2).sum()); G += 1
    df = len(x) - G
    return float(np.sqrt(ssw / df)) if df > 0 else float("nan")


def d3_stats(vec):
    """[3.3 D3] (i) max(p+, p-) = larger share of same-sign paired differences, (ii) dz = mean / SD (ddof = 1) of the paired differences across worlds."""
    x = vec.x
    if len(x) < 2:
        return dict(n=int(len(x)), p_plus=np.nan, p_minus=np.nan, p_same=np.nan, dz=np.nan)
    pp, pm = float((x > 0).mean()), float((x < 0).mean()); sd = float(x.std(ddof=1))
    return dict(n=int(len(x)), p_plus=pp, p_minus=pm, p_same=max(pp, pm), dz=float(x.mean() / sd) if sd > 0 else float("nan"))


def effect_point(num, cal, nD, denom="D1"):
    """[3.2] N_l = mean over drives of the drive mean of the paired differences; sigma_ref = SD (ddof 1) of the calibration-group baseline run values
    (D1) or the pooled within-donor-date SD (D2).  Returns (N, sigma, d)."""
    N = mean_of_drive_means(num, nD)
    sig = sd_ddof1(cal.x) if denom == "D1" else within_donor_sd(cal.x, cal.g)
    return N, sig, (N / sig if (np.isfinite(sig) and sig > 0) else float("nan"))


def interval(rep, level=0.95):
    """Percentile interval (numpy linear quantiles) of the finite replicates.  Returns (lo, hi, n_invalid)."""
    rep = np.asarray(rep, float); ok = np.isfinite(rep); a = (1 - level) / 2
    if not ok.any():
        return float("nan"), float("nan"), int((~ok).sum())
    return float(np.quantile(rep[ok], a)), float(np.quantile(rep[ok], 1 - a)), int((~ok).sum())


def upper95(rep):
    """One-sided 95 % upper bound = 95th percentile of the finite replicates [4.0 item 5]."""
    rep = np.asarray(rep, float); rep = rep[np.isfinite(rep)]
    return float(np.quantile(rep, 0.95)) if len(rep) else float("nan")


def _drive_sums(vec, nD):
    n = np.bincount(vec.d, minlength=nD).astype(float)
    s = np.bincount(vec.d, weights=vec.x, minlength=nD)
    ss = np.bincount(vec.d, weights=vec.x ** 2, minlength=nD)
    return n, s, ss


def boot_num(vec, M):
    """Drive-cluster replicate of the numerator: mean over the resampled drives (with their multiplicities) of the drive means; drives without runs are left out."""
    mu, n = drive_mean_vec(vec, M.shape[1]); has = (n > 0).astype(float); mu0 = np.where(n > 0, mu, 0.0)
    den = M @ has
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (M @ mu0) / np.where(den > 0, den, 1), np.nan)


def boot_sd_d1(cal, M):
    """Drive-cluster replicate of the D1 denominator (SD, ddof 1, of the resampled calibration-group runs), via per-drive sufficient statistics."""
    n, s, ss = _drive_sums(cal, M.shape[1])
    N, S, SS = M @ n, M @ s, M @ ss
    with np.errstate(invalid="ignore", divide="ignore"):
        var = (SS - S ** 2 / np.where(N > 0, N, 1)) / (N - 1)
    return np.where((N > 1) & (var > 0), np.sqrt(np.maximum(var, 0)), np.nan)


def boot_sd_d2(cal, M, nG):
    """Drive-cluster replicate of the D2 denominator (pooled within-donor SD) via per-(drive, date) sufficient statistics."""
    nD = M.shape[1]; ok = cal.g >= 0
    n = np.zeros((nD, nG)); s = np.zeros((nD, nG)); ss = np.zeros((nD, nG))
    np.add.at(n, (cal.d[ok], cal.g[ok]), 1.0); np.add.at(s, (cal.d[ok], cal.g[ok]), cal.x[ok]); np.add.at(ss, (cal.d[ok], cal.g[ok]), cal.x[ok] ** 2)
    Ng, Sg, SSg = M @ n, M @ s, M @ ss
    with np.errstate(invalid="ignore", divide="ignore"):
        within = np.where(Ng > 0, SSg - Sg ** 2 / np.where(Ng > 0, Ng, 1), 0.0)
        df = Ng.sum(1) - (Ng > 0).sum(1)
        return np.where(df > 0, np.sqrt(np.maximum(within.sum(1), 0) / np.where(df > 0, df, 1)), np.nan)


def boot_effect(num, cal, M, nG, denom="D1"):
    """[3.4] replicate d = numerator / denominator, both recomputed on the same drive resample (numerator from the fault worlds of the drawn drives, denominator from the
    calibration-group worlds of the drawn drives).  Returns the replicate array (NaN where the denominator is 0 / undefined)."""
    nu = boot_num(num, M); de = boot_sd_d1(cal, M) if denom == "D1" else boot_sd_d2(cal, M, nG)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(np.isfinite(de) & (de > 0), nu / de, np.nan)


def _donor_weights(vec, Mg):
    """Per-run weights (B, n): how often the run's donor date was drawn."""
    g = np.where(vec.g >= 0, vec.g, 0)
    W = Mg[:, g].astype(float); W[:, vec.g < 0] = 0.0
    return W


def boot_num_donor(vec, Mg, nD):
    """[3.4] donor-date-cluster replicate of the numerator: within each drive a weighted mean (weight = draws of the world's date), then the mean over drives that have
    positive total weight."""
    W = _donor_weights(vec, Mg); A = np.zeros((len(vec.x), nD)); A[np.arange(len(vec.x)), vec.d] = 1.0
    Ws = W @ A; WX = (W * vec.x[None, :]) @ A
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = np.where(Ws > 0, WX / np.where(Ws > 0, Ws, 1), 0.0)
    has = (Ws > 0).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(has > 0, mu.sum(1) / np.where(has > 0, has, 1), np.nan)


def boot_sd_d1_donor(cal, Mg):
    """[3.4] weighted SD of the calibration group with weight = draws of the world's date; frequency-weight convention (= SD, ddof 1, of the replicated sample)."""
    W = _donor_weights(cal, Mg); N = W.sum(1); S = W @ cal.x; SS = W @ (cal.x ** 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        var = (SS - S ** 2 / np.where(N > 0, N, 1)) / (N - 1)
    return np.where((N > 1) & (var > 0), np.sqrt(np.maximum(var, 0)), np.nan)


def boot_effect_donor(num, cal, Mg, nD):
    nu = boot_num_donor(num, Mg, nD); de = boot_sd_d1_donor(cal, Mg)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(np.isfinite(de) & (de > 0), nu / de, np.nan)


def effect_size_full(num, cal, nD, nG, hyp, level_no, B=BOOT_B, with_d2=True, with_donor=True):
    """[3.2-3.4] everything about one level / one R setting: dNIS (= N), D1 / D2 denominators and d with drive-cluster 95 % intervals, D3, donor-date-cluster
    interval (D1, sensitivity), 'small' (equivalence) flags.  `num` = paired Vec of the fault level, `cal` = calibration-group baseline Vec of the same setting and window."""
    N, s1, d1 = effect_point(num, cal, nD, "D1"); _, s2, d2 = effect_point(num, cal, nD, "D2")
    out = dict(N=N, sigma_D1=s1, sigma_D2=s2, d_D1=d1, d_D2=d2, n_worlds=int(len(num)), n_cal=int(len(cal)), n_drives=int((np.bincount(num.d, minlength=nD) > 0).sum()), D3=d3_stats(num))
    if B and len(num) and len(cal):
        M = count_matrix(boot_idx(hyp, level_no, nD, B), nD)
        r1 = boot_effect(num, cal, M, nG, "D1"); lo, hi, bad = interval(r1)
        out.update(ci_D1=(lo, hi), n_invalid_D1=bad, small_D1=in_closed_interval(lo, hi))
        if with_d2:
            r2 = boot_effect(num, cal, M, nG, "D2"); lo2, hi2, bad2 = interval(r2)
            out.update(ci_D2=(lo2, hi2), n_invalid_D2=bad2, small_D2=in_closed_interval(lo2, hi2))
        if with_donor and nG > 1:
            Mg = count_matrix(boot_idx(hyp, level_no, nG, B), nG); rd = boot_effect_donor(num, cal, Mg, nD); lod, hid, badd = interval(rd)
            out.update(ci_D1_donor=(lod, hid), n_invalid_donor=badd)
        out["rep_D1"] = r1
    else:
        out.update(ci_D1=(np.nan, np.nan), small_D1=False)
    return out


def mean_ci_drive(vec_or_dd, nD=None, hyp=0, level_no=0, B=BOOT_B):
    """Drive-cluster percentile CI of a mean of drive means.  Accepts a Vec (needs nD) or a dict drive -> list."""
    if isinstance(vec_or_dd, Vec):
        M = count_matrix(boot_idx(hyp, level_no, nD, B), nD); rep = boot_num(vec_or_dd, M)
    else:
        dm = delta_drive_means(vec_or_dd); dm = dm[np.isfinite(dm)]
        idx = np.random.default_rng([BOOT_SEED, hyp, level_no]).integers(0, len(dm), (B, len(dm))); rep = dm[idx].mean(1)
    return interval(rep)[:2]


def delta_cov_vec(idx, label, setting, T, group="fault"):
    """Vec of cov_T(fault) - cov_T(same-world baseline) over the worlds (for donor-cluster intervals of Delta_T)."""
    ds, ss, gs, xs = [], [], [], []
    for r in idx.runs_of(label, setting, group):
        b = idx.rec.get(("base", setting, r["drive"], r["seed"]))
        if b is None or b.get("failed"):
            continue
        cv = (r.get("cov") or {}).get(T, (r.get("cov") or {}).get(str(T), np.nan)); cb = (b.get("cov") or {}).get(T, (b.get("cov") or {}).get(str(T), np.nan))
        if np.isfinite(cv) and np.isfinite(cb):
            ds.append(idx.di[r["drive"]]); ss.append(r["seed"]); gs.append(idx.gi.get(r.get("donor"), -1)); xs.append(cv - cb)
    return Vec(np.array(ds, int), np.array(ss, int), np.array(gs, int), np.array(xs, float))


def delta_cov_donor_ci(vec, nD, nG, hyp, level_no, B=BOOT_B):
    """[3.1] donor-date-cluster 95 % interval of Delta_T (sensitivity; not part of any test)."""
    if not len(vec) or nG < 2:
        return float("nan"), float("nan")
    Mg = count_matrix(boot_idx(hyp, level_no, nG, B), nG)
    return interval(boot_num_donor(vec, Mg, nD))[:2]


# =============================================================================================== 5. detectors (unpaired / paired, power, V4)
def _drive_avg_matrix(d, nD):
    A = np.zeros((nD, len(d))); A[d, np.arange(len(d))] = 1.0
    cnt = A.sum(1); A = A / np.where(cnt > 0, cnt, 1)[:, None]
    return A, (cnt > 0).astype(float)


def power_point(rej_vec, nD):
    """[4.0 item 5] drive-clustered detection power: share of detected runs within a drive, then the mean over drives.  rej_vec: Vec with x in {0, 1}."""
    return mean_of_drive_means(rej_vec, nD)


def _thr_q(mode, alpha):
    return {"two": [alpha / 2, 1 - alpha / 2], "up": [1 - alpha], "dn": [alpha]}[mode]


def _thr_from_q(Q, mode):
    if mode == "two":
        return Q[:, 0], Q[:, 1]
    return Q[:, 0], None


def boot_power(cal_x, cal_d, fault, M, mode, alpha):
    """[4.0 item 5] power replicates: each drive resample draws the SAME drives for the calibration data and the fault worlds, thresholds are RE-CALIBRATED on the resampled
    calibration data (empirical quantiles of the multiset), power = mean over drawn drives of the within-drive detection share.  cal_x / cal_d: calibration values (or seed-pair
    differences) and their drive indices.  Returns the replicate array."""
    nD = M.shape[1]; W = M[:, cal_d]
    Q = weighted_quantiles(cal_x, W, _thr_q(mode, alpha))
    lo, hi = _thr_from_q(Q, mode)
    x = fault.x[:, None]
    with np.errstate(invalid="ignore"):
        if mode == "two":
            rej = (x < lo[None, :]) | (x > hi[None, :])
        elif mode == "up":
            rej = x > lo[None, :]
        else:
            rej = x < lo[None, :]
    rej = rej & np.isfinite(Q[:, 0])[None, :]
    A, has = _drive_avg_matrix(fault.d, nD)
    P = A @ rej.astype(float)                                  # (nD, B)
    Mf = M.T.astype(float)
    den = (Mf * has[:, None]).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (Mf * P).sum(0) / np.where(den > 0, den, 1), np.nan)


def unpaired_eval(cal, val, fault, nD, mode="two", alpha=ALPHA_TWO, hyp=None, level_no=0, B=0):
    """One unpaired scalar-statistic detector on one level.  Threshold from the calibration group only [4.0 item 2]; false-alarm rate on the validation group (pooled share of
    runs); power = drive-clustered rejection share of the fault runs; optional bootstrap (B > 0: interval and one-sided 95 % upper bound, thresholds re-calibrated on each resample)."""
    thr = quantile_thresholds(cal.x, alpha)
    fa = float(rejects(val.x, thr, mode).mean()) if len(val) else float("nan")
    pw = power_point(Vec(fault.d, fault.s, fault.g, rejects(fault.x, thr, mode).astype(float)), nD) if len(fault) else float("nan")
    out = dict(thr=thr, fa=fa, n_val=int(len(val)), v4=v4_pass(fa), power=pw, n=int(len(fault)))
    if B and hyp is not None and len(fault) and len(cal):
        M = count_matrix(boot_idx(hyp, level_no, nD, B), nD); rep = boot_power(cal.x, cal.d, fault, M, mode, alpha)
        lo, hi, bad = interval(rep); out.update(ci=(lo, hi), ub95=upper95(rep), n_invalid=bad)
    return out


def seed_pair_diff_vec(vec):
    """[4.2] all ordered seed pairs (a != b) of fault-free run values within a drive: x_a - x_b, labelled by drive (c2_analysis.seed_pair_diffs)."""
    ds, xs = [], []
    for d in np.unique(vec.d):
        m = vec.d == d; seeds = vec.s[m]; x = vec.x[m]
        if len(np.unique(seeds)) != len(seeds):                      # one value per (drive, seed)
            raise ValueError("duplicate (drive, seed) in the calibration vector")
        diff = (x[:, None] - x[None, :])[~np.eye(len(x), dtype=bool)]
        ds.append(np.full(len(diff), d)); xs.append(diff)
    if not ds:
        return empty_vec()
    d = np.concatenate(ds)
    return Vec(d.astype(int), np.zeros(len(d), int), np.zeros(len(d), int), np.concatenate(xs))


def paired_eval(cal_pairs, val_pairs, fault_diff, nD, mode="two", alpha=ALPHA_TWO, hyp=None, level_no=0, B=0):
    """Paired detector (fault - same-world baseline vs seed-pair thresholds of fault-free runs), same output as unpaired_eval; the validation false-alarm rate is the share of
    validation-group seed-pair differences beyond the thresholds (strongly dependent pairs: effective n ~ number of runs)."""
    thr = quantile_thresholds(cal_pairs.x, alpha)
    fa = float(rejects(val_pairs.x, thr, mode).mean()) if len(val_pairs) else float("nan")
    pw = power_point(Vec(fault_diff.d, fault_diff.s, fault_diff.g, rejects(fault_diff.x, thr, mode).astype(float)), nD) if len(fault_diff) else float("nan")
    out = dict(thr=thr, fa=fa, n_val=int(len(val_pairs)), v4=v4_pass(fa), power=pw, n=int(len(fault_diff)))
    if B and hyp is not None and len(fault_diff) and len(cal_pairs):
        M = count_matrix(boot_idx(hyp, level_no, nD, B), nD); rep = boot_power(cal_pairs.x, cal_pairs.d, fault_diff, M, mode, alpha)
        lo, hi, bad = interval(rep); out.update(ci=(lo, hi), ub95=upper95(rep), n_invalid=bad)
    return out


def within_donor_pair_diffs(runs):
    """[4.2 / P6] runs = list of (drive, donor, x) of fault-free runs: centre on the drive mean, then per donor date all ordered pairs of different runs
    (c2_supp_lib.within_donor_pair_diffs).  Returns dict donor -> array."""
    by_drv = {}
    for d, _, x in runs:
        if np.isfinite(x):
            by_drv.setdefault(d, []).append(x)
    mu = {d: float(np.mean(v)) for d, v in by_drv.items()}
    by_don = {}
    for d, don, x in runs:
        if np.isfinite(x):
            by_don.setdefault(don, []).append(x - mu[d])
    out = {}
    for don, v in by_don.items():
        v = np.asarray(v)
        out[don] = (v[:, None] - v[None, :])[~np.eye(len(v), dtype=bool)]
    return out


def donor_power(runs_diff, donor_thr, nD, mode="two"):
    """Drive-clustered rejection share using the threshold of each run's own donor date.  runs_diff: list of (drive_index, donor, paired diff)."""
    d = np.array([r[0] for r in runs_diff], int); rej = np.array([float(rejects(r[2], donor_thr[r[1]], mode)) if r[1] in donor_thr else np.nan for r in runs_diff], float)
    ok = np.isfinite(rej)
    return power_point(Vec(d[ok], np.zeros(ok.sum(), int), np.zeros(ok.sum(), int), rej[ok]), nD)


# =============================================================================================== 6. sequence detectors (design 4.3, 4.4)
YTYPES = {"pos": "y_pos", "vel": "y_vel", "pv": "y_pj", "jen": "j_en", "jfull": "j_full"}     # [4.3, 4.6] y = position NIS | velocity NIS | position + velocity | J^EN | J^full
CUSUM_YTYPES = ("pos", "vel", "pv")                                                           # CUSUM variants of [4.3]: c1 (pos), c1-v, c1-pv
_C0_CACHE = {}


def cusum_series(y, mu0, kappa, direction="up"):
    """[4.3 c1 / c2] explicit recursion g_0 = 0; g_k = max(0, g_{k-1} + (y_k - mu0) - kappa)  (up);  g_k = max(0, g_{k-1} + (mu0 - y_k) - kappa)  (down).  Returns all g_k."""
    sgn = 1.0 if direction == "up" else -1.0
    g = 0.0; out = np.empty(len(y))
    for k, v in enumerate(np.asarray(y, float)):
        g = max(0.0, g + sgn * (v - mu0) - kappa); out[k] = g
    return out


def cusum_max(y, mu0, kappa, direction="up"):
    """[4.3] M = max_k g_k, in closed form: with S_k = cumsum(sgn (y - mu0) - kappa) and S_0 = 0, g_k = S_k - min_{0<=j<=k} S_j (reflection); equal to cusum_series(...).max()."""
    y = np.asarray(y, float)
    if len(y) == 0:
        return float("nan")
    sgn = 1.0 if direction == "up" else -1.0
    s = np.cumsum(sgn * (y - mu0) - kappa)
    runmin = np.minimum.accumulate(np.minimum(s, 0.0))
    return float(np.max(s - runmin))


def window_means(y, N):
    """Sliding means of N consecutive updates (k >= N).  Empty if len(y) < N."""
    y = np.asarray(y, float)
    if len(y) < N:
        return np.zeros(0)
    c = np.concatenate([[0.0], np.cumsum(y)])
    return (c[N:] - c[:-N]) / N


def window_extreme(y, N, direction="max"):
    """[4.3 c3] max (up) or min (down) over k >= N of the mean of the last N accepted updates; NaN if the run has fewer than N updates (excluded and counted by the caller).
    The cumulative sum over a fixed window equals N times this mean, same detections."""
    w = window_means(y, N)
    if not len(w):
        return float("nan")
    return float(w.max() if direction == "max" else w.min())


def c0_exceed(y):
    """[4.3 c0] Tanil-style: q_k = sum_{i<=k} y_i against the chi2(2k) 95th percentile (y = position NIS, 2 dims).  Returns (exceeded at the window end, exceeded at any k)."""
    y = np.asarray(y, float)
    if not len(y):
        return float("nan"), float("nan")
    n = len(y)
    if n not in _C0_CACHE:
        _C0_CACHE.clear(); _C0_CACHE[n] = _st.chi2.ppf(0.95, 2 * np.arange(1, n + 1))
    thr = _C0_CACHE[n]; q = np.cumsum(y)
    return float(q[-1] > thr[-1]), float((q > thr).any())


def seq_window(seq, win):
    """Accepted-update arrays of one run restricted to the detector window: 'init' = all stored (t >= t_stat0), 'bias' = t >= t_eff0."""
    if win == "init":
        return seq
    m = seq["t"] >= seq["t_eff0"]
    return {k: (v[m] if isinstance(v, np.ndarray) and v.shape == seq["t"].shape else v) for k, v in seq.items()}


def seq_cal_params(cal_seqs, win="init"):
    """[4.3 parameters] mu0^W and sigma0^W of every y-type: pooled over ALL accepted updates of the calibration-group runs (each update weight 1), SD ddof 1.
    Also per-date sums for the date-reference versions (c1-d, c3-d): {date index: (sum, count)} of y_pos, and each run's own (sum, count) is returned by seq_own_sums."""
    out = {}
    for yt, key in YTYPES.items():
        ys = [seq_window(s, win)[key] for s in cal_seqs]
        ys = np.concatenate(ys) if ys else np.zeros(0)
        out[yt] = (float(ys.mean()), float(ys.std(ddof=1))) if len(ys) > 1 else (float("nan"), float("nan"))
    return out


def seq_date_sums(cal_items, win="init"):
    """cal_items: list of (date index, seq).  Returns {date: (sum of y_pos, count)} over accepted updates in the window."""
    out = defaultdict(lambda: [0.0, 0])
    for g, s in cal_items:
        y = seq_window(s, win)["y_pos"]; out[g][0] += float(y.sum()); out[g][1] += int(len(y))
    return {g: (v[0], v[1]) for g, v in out.items()}


def seq_run_stats(seq, win, params, date_ref=None):
    """[4.3] all sequence statistics of one run in window `win`.  params from seq_cal_params.  date_ref = reference mean mu0 of the run's donor date for the c1-d / c3-d versions
    (c1-d: CUSUM with mu0 = date reference; c3-d: window-mean maximum minus the date reference, see notes).  Keys: 'c1|<c>|<yt>', 'c2|<c>|<yt>' (CUSUM up / down),
    'c3|<N>|<yt>', 'c3dn|<N>|<yt>' (window max / min), 'c1d|<c>|pos', 'c3d|<N>|pos', 'c0|end', 'c0|any'."""
    w = seq_window(seq, win); out = {}
    for yt, key in YTYPES.items():
        y = w[key]; mu0, sg0 = params[yt]
        if yt in CUSUM_YTYPES:
            for c in KAPPA_GRID:
                out[f"c1|{c:g}|{yt}"] = cusum_max(y, mu0, c * sg0, "up"); out[f"c2|{c:g}|{yt}"] = cusum_max(y, mu0, c * sg0, "dn")
        for N in WIN_GRID:
            out[f"c3|{N}|{yt}"] = window_extreme(y, N, "max"); out[f"c3dn|{N}|{yt}"] = window_extreme(y, N, "min")
    y = w["y_pos"]; sg0 = params["pos"][1]
    for c in KAPPA_GRID:
        out[f"c1d|{c:g}|pos"] = cusum_max(y, date_ref, c * sg0, "up") if date_ref is not None else float("nan")
    for N in WIN_GRID:
        v = window_extreme(y, N, "max"); out[f"c3d|{N}|pos"] = (v - date_ref) if date_ref is not None else float("nan")
    out["c0|end"], out["c0|any"] = c0_exceed(y)
    return out


def x1_segments(seq):
    """[4.4 / 2.3] reference = accepted updates with t_stat0 <= t < t0 + 800 s; monitoring = t >= t0 + 860 s.  Requires seq['t0'] (trajectory start in the filter clock).
    Returns (ref arrays dict, monitoring arrays dict) or None if t0 is unknown."""
    t0 = seq.get("t0", float("nan"))
    if not np.isfinite(t0):
        return None
    t = seq["t"]; ref = t < t0 + X1_T_ON; mon = t >= t0 + X1_T_ON + X1_RAMP
    pick = lambda m: {k: v[m] for k, v in seq.items() if isinstance(v, np.ndarray) and v.shape == t.shape}
    return pick(ref), pick(mon)


def x1_run_stats(seq, params_init, ytypes=("pos", "vel")):
    """[4.4] c4a (CUSUM with the run's own reference-segment mean, kappa = c sigma0^init, over the monitoring segment) and c4b (monitoring mean minus reference mean).
    Runs with fewer than X1_MIN_REF reference updates (or no monitoring segment) get NaN.  Keys 'c4a|<c>|<yt>', 'c4b|<yt>'."""
    out = {}
    seg = x1_segments(seq)
    for yt in ytypes:
        key = YTYPES[yt]
        for c in KAPPA_GRID:
            out[f"c4a|{c:g}|{yt}"] = float("nan")
        out[f"c4b|{yt}"] = float("nan")
        if seg is None:
            continue
        ref, mon = seg[0][key], seg[1][key]
        if len(ref) < X1_MIN_REF or len(mon) < 1:
            continue
        mu_ref = float(ref.mean())
        for c in KAPPA_GRID:
            out[f"c4a|{c:g}|{yt}"] = cusum_max(mon, mu_ref, c * params_init[yt][1], "up")
        out[f"c4b|{yt}"] = float(mon.mean() - mu_ref)
    return out


def n_seq(power_by_level, v4_ok):
    """[4.3] n_seq = number of H2 levels whose power (point estimate, main parameters) is >= 0.4 for a statistic that passed V4 (in the level's own window).  c1 and c3 are counted
    separately and the larger count is taken.  A level for which NEITHER c1 nor c3 passed V4 in its window is NOT JUDGED: it is left out of the denominator and listed (it must never be
    counted as 'not detected', design 6.5).  power_by_level: {stat: {level: power}}; v4_ok: {(stat, window): bool}.
    Returns (n_seq, state, not_judged): state 'inconclusive' if no level can be judged at all."""
    judged = [lb for lb in H2_LEVELS if v4_ok.get(("c1", window_of(lb))) or v4_ok.get(("c3", window_of(lb)))]
    not_judged = [lb for lb in H2_LEVELS if lb not in judged]
    if not judged:
        return None, "inconclusive", not_judged
    counts = {s_: sum(1 for lb in judged if v4_ok.get((s_, window_of(lb))) and seen_side(power_by_level.get(s_, {}).get(lb, float("nan")))) for s_ in ("c1", "c3")}
    return max(counts.values()), "ok", not_judged


def h4_verdict(n, state, not_judged=()):
    """[4.3 table, 6.5] mechanical verdict of H4.  Levels without any valid statistic make the verdict INCONCLUSIVE unless n_seq >= 4 already."""
    nj = list(not_judged)
    if state == "inconclusive":
        return "INCONCLUSIVE (thresholds not valid: neither c1 nor c3 passed V4 at any level); must not be written as 'the sequential tests did not catch it'"
    m = len(H2_LEVELS) - len(nj)
    if n >= N_SEQ_MIN_FULL:
        return f"SEQUENCE DETECTS (n_seq = {n} of {m} judged levels >= 4)" + (f"; levels not judged (thresholds not valid): {nj}" if nj else "")
    if nj:
        return (f"INCONCLUSIVE (thresholds not valid at {len(nj)} levels): n_seq = {n} among the {m} levels with valid thresholds; levels not judged: {nj}; "
                "these levels must not be written as 'not detected'")
    if n >= 1:
        return "PARTIAL (1 <= n_seq <= 3)"
    return "NOT DETECTED (n_seq = 0)"


def x1_verdict(v4_ok, gate_ok, power_pos_k6, power_pos_k16, cusum_ok=True):
    """[4.4 table, validity gate] X1 reading for the position-NIS version: at least one position statistic must pass V4 and the speed-NIS gate (c4a speed power at k=16 >= 0.8) must hold.
    power_pos_k6 / k16: the best (max) main-parameter power over the position statistics that passed V4.  cusum_ok False = c4a did not pass V4, so the negative sentence may not mention the CUSUM."""
    if not v4_ok or not gate_ok:
        return "INCONCLUSIVE"
    pw = [x for x in (power_pos_k6, power_pos_k16) if np.isfinite(x)]       # a NaN power (no usable run) is 'not judged', never 'not detected'
    if not pw:
        return "INCONCLUSIVE"
    if max(pw) >= SEEN:
        return "SEQUENTIAL STATISTIC DETECTS (position NIS, with a reference segment)"
    if len(pw) < 2:
        return "INCONCLUSIVE"
    if not cusum_ok:
        return "NOT DETECTED by the two-segment mean difference (c4b) with a reference segment; c4a (CUSUM) did not pass V4 and is not used"
    return "NOT DETECTED even with a reference segment (both levels < 0.4)"


LB_LAG = 10                                         # [4.3 (d)] Ljung-Box lag (c2_detectors_lib.LB_LAG)


def lag1_autocorr(ze, zn, t, max_dt=1.5):
    """[4.3] lag-1 autocorrelation of the standardised position innovation, E and N averaged, pairs of consecutive updates <= max_dt s apart (c2_supp_lib.lag1_autocorr)."""
    t = np.asarray(t, float); ok = np.diff(t) <= max_dt; out = []
    for z in (np.asarray(ze, float), np.asarray(zn, float)):
        a, b = z[:-1][ok], z[1:][ok]
        if len(a) < 10 or a.std() == 0 or b.std() == 0:
            continue
        out.append(float(np.corrcoef(a, b)[0, 1]))
    return float(np.mean(out)) if out else float("nan")


def ljung_box_q(x, h=LB_LAG):
    """Ljung-Box Q = n(n+2) sum_{k<=h} r_k^2 / (n-k) (c2_detectors_lib.ljung_box_q); NaN if n <= h+1 or constant."""
    x = np.asarray(x, float); x = x[np.isfinite(x)]; n = len(x)
    if n <= h + 1:
        return float("nan")
    xc = x - x.mean(); d = float(xc @ xc)
    if d <= 0:
        return float("nan")
    r = np.array([xc[:-k] @ xc[k:] for k in range(1, h + 1)]) / d
    return float(n * (n + 2) * np.sum(r ** 2 / (n - np.arange(1, h + 1))))


def lb_innov(ze, zn, h=LB_LAG):
    q = [ljung_box_q(z, h) for z in (ze, zn)]; q = [v for v in q if np.isfinite(v)]
    return float(np.mean(q)) if q else float("nan")


# =============================================================================================== 7. per-run features from the series, self-consistency (design 2.4, 5.8)
def _a(ser, k):
    return np.asarray(ser[k], float)


def jp_terms(rpos, rvel, rv, rcal=None):
    """[4.6] per-update J^EN = rpos_E^2/R_EE + rpos_N^2/R_NN and J^full = rpos' Rp^-1 rpos (3 axes) + rvel' Rv^-1 rvel (2 axes); R = rv x the R table values.  rpos (n, 3), rvel (n, 2);
    NaN rows of rpos (position update skipped) contribute nothing to J^full's position part (velocity part only)."""
    rpos = np.asarray(rpos, float); rvel = np.asarray(rvel, float)
    rc = rcal if rcal is not None else rcal_values()
    Rp = np.asarray(rc["pos"], float) * rv; Rv = np.asarray(rc["vel"], float) * rv
    jen = rpos[:, 0] ** 2 / Rp[0] + rpos[:, 1] ** 2 / Rp[1]
    pos_part = np.where(np.isfinite(rpos).all(1), (rpos ** 2 / Rp[None, :]).sum(1), 0.0)
    jfull = pos_part + (rvel ** 2 / Rv[None, :]).sum(1)
    return jen, jfull


def series_features(ser, hdr, rv, keep_seq=True):
    """Everything the analysis needs from one run's series, computed in float64 from the stored arrays.
    ser: dict with t, ci, status and the SERIES_COLS arrays; hdr: dict with t_stat0, t_eff0 (and optionally t0, rho); rv: the run's R multiplier.
    Returns dict(x={win: {nis, nisv, j_en, j_full, n}}, mech={win: {e2, nu2, nn2, ne, n}, rho}, seq=...|None).
    Windows [4.0 item 1]: 'init' = status 1 and t >= t_stat0; 'bias' = status 1 and t >= t_eff0.  rho [5.2] = median over executed updates (status 1 or 2, t >= t_stat0)
    of (S_EE + S_NN - trRp_EN) / trRp_EN (trRp_EN from the header = the run's own tr(R_p)_EN)."""
    t = _a(ser, "t"); st = np.asarray(ser["status"]); acc = st == 1
    t_stat0, t_eff0 = float(hdr["t_stat0"]), float(hdr["t_eff0"])
    nis = _a(ser, "nis_pos"); nisv = _a(ser, "nis_vel")
    eE = _a(ser, "ep_E") - _a(ser, "shift_E"); eN = _a(ser, "ep_N") - _a(ser, "shift_N")          # measurement-frame prediction error e = ep - shift [5.2]
    nuE, nuN = _a(ser, "nu_E"), _a(ser, "nu_N")
    nE, nN = nuE + eE, nuN + eN                                                                    # nu = n - e  ->  n = nu + e
    e2 = eE ** 2 + eN ** 2; nu2 = nuE ** 2 + nuN ** 2; nn2 = nE ** 2 + nN ** 2; ne = nE * eE + nN * eN
    rpos = np.stack([_a(ser, "rpos_E"), _a(ser, "rpos_N"), _a(ser, "rpos_U")], 1); rvel = np.stack([_a(ser, "rvel_E"), _a(ser, "rvel_N")], 1)
    jen, jfull = jp_terms(rpos, rvel, rv)
    out = dict(x={}, mech={})
    for win, t0 in (("init", t_stat0), ("bias", t_eff0)):
        m = acc & (t >= t0); c = int(m.sum())
        mean = lambda v: float(np.mean(v[m])) if c else float("nan")
        out["x"][win] = dict(nis=mean(nis), nisv=mean(nisv), j_en=mean(jen), j_full=mean(jfull), n=c)
        out["mech"][win] = dict(e2=mean(e2), nu2=mean(nu2), nn2=mean(nn2), ne=mean(ne), n=c)
    ex = ((st == 1) | (st == 2)) & (t >= t_stat0)
    trR = hdr.get("trRp_EN")                                  # tr(R_p)_EN of this run (rv multiplied in), stored by the simulation
    if trR is None:
        out["mech"]["rho"] = float("nan")
    else:
        rho_k = (_a(ser, "S_EE") + _a(ser, "S_NN") - trR) / trR
        out["mech"]["rho"] = float(np.median(rho_k[ex])) if ex.any() else float("nan")
    if keep_seq:
        m = acc & (t >= t_stat0)
        with np.errstate(invalid="ignore", divide="ignore"):
            zE = nuE / np.sqrt(_a(ser, "S_EE")); zN = nuN / np.sqrt(_a(ser, "S_NN"))        # standardised innovations (lag-1 / Ljung-Box description, [4.3])
        out["seq"] = dict(t=t[m], y_pos=nis[m], y_vel=nisv[m], y_pj=nis[m] + nisv[m], j_en=jen[m], j_full=jfull[m], z_E=zE[m], z_N=zN[m],
                          t_stat0=t_stat0, t_eff0=t_eff0, t0=float(hdr.get("t0", float("nan"))))
    else:
        out["seq"] = None
    return out


def selfcheck_series(ser, hdr, stats_win, rv):
    """[5.8 items 1-3] analysis-side self-consistency of one stored series: (1) window means of the position NIS recomputed from the float32 series against stats_win
    (relative difference <= 1e-6), (3) position NIS recomputed from nu_E, nu_N, S_EE, S_NN, S_EN against the stored column (relative <= 1e-5, every row),
    (2) rho recomputed from S_EE + S_NN against the stored {"init", "bias"} medians (relative <= 1e-5; a missing rho fails).  Returns dict(ok, details)."""
    t = _a(ser, "t"); st = np.asarray(ser["status"]); acc = st == 1
    nis = _a(ser, "nis_pos")
    d = {}
    for win, t0 in (("init", float(hdr["t_stat0"])), ("bias", float(hdr["t_eff0"]))):
        ref = (stats_win or {}).get(win, {}).get("nis_mean")
        if ref is None or not np.isfinite(ref):
            continue
        m = acc & (t >= t0)
        v = float(nis[m].mean()) if m.any() else float("nan")
        d[f"rel_mean_{win}"] = abs(v - ref) / max(abs(ref), 1e-300)
    SEE, SNN, SEN = _a(ser, "S_EE"), _a(ser, "S_NN"), _a(ser, "S_EN"); nuE, nuN = _a(ser, "nu_E"), _a(ser, "nu_N")
    det = SEE * SNN - SEN ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        re_ = (nuE ** 2 * SNN - 2 * nuE * nuN * SEN + nuN ** 2 * SEE) / det
        rel = np.abs(re_ - nis) / np.maximum(np.abs(nis), 1e-300)
    d["max_rel_nispos_rows"] = float(np.nanmax(rel)) if np.isfinite(rel).any() else float("nan")
    ok = all(v <= 1e-6 for k, v in d.items() if k.startswith("rel_mean_")) and (not np.isfinite(d["max_rel_nispos_rows"]) or d["max_rel_nispos_rows"] <= 1e-5)
    # (b) speed NIS recomputed from nuv, Sv (the speed detectors d / d-u / H5 come from the series only), relative <= 1e-5 on every row
    vE, vN = _a(ser, "nuv_E"), _a(ser, "nuv_N"); SvE, SvN, SvEN = _a(ser, "Sv_EE"), _a(ser, "Sv_NN"), _a(ser, "Sv_EN")
    with np.errstate(invalid="ignore", divide="ignore"):
        rv_ = (vE ** 2 * SvN - 2 * vE * vN * SvEN + vN ** 2 * SvE) / (SvE * SvN - SvEN ** 2)
        relv = np.abs(rv_ - _a(ser, "nis_vel")) / np.maximum(np.abs(_a(ser, "nis_vel")), 1e-300)
    d["max_rel_nisvel_rows"] = float(np.nanmax(relv)) if np.isfinite(relv).any() else float("nan")
    ok = ok and (not np.isfinite(d["max_rel_nisvel_rows"]) or d["max_rel_nisvel_rows"] <= 1e-5)
    # (2) rho (design 5.8 item 2, R2_OUTPUT_SCHEMA s3): jsonl stores rho = {"init", "bias"}: the median over the ACCEPTED updates (status 1) in the window of
    # tr(HPH')_EN / tr(R_p)_EN; recomputed here from the series as (S_EE + S_NN - trRp_EN) / trRp_EN with the stored trRp_EN, relative difference <= 1e-5 (float32 series).  Only this definition is accepted.
    # A successful cell without rho is a V2 failure (the format promises it).
    rho_stored = hdr.get("rho") if isinstance(hdr.get("rho"), dict) else None
    trR = hdr.get("trRp_EN")
    if trR is None:                                                       # the denominator is the run's own stored tr(R_p)_EN (rv included); without it rho cannot be re-computed
        d["trRp_missing"] = True; ok = False
    if rho_stored is None:
        d["rel_rho"] = None; d["rho_missing"] = True; ok = False
    elif trR is not None:
        r_k = (SEE + SNN - trR) / trR; rels = []
        for win, t0_ in (("init", float(hdr["t_stat0"])), ("bias", float(hdr["t_eff0"]))):
            m = (st == 1) & (t >= t0_)
            mine = float(np.median(r_k[m])) if m.any() else float("nan"); ref = rho_stored.get(win, float("nan"))
            ref = float("nan") if ref is None else float(ref)
            if np.isnan(mine) and np.isnan(ref):
                continue
            rels.append(abs(mine - ref) / max(abs(ref), 1e-12) if (np.isfinite(mine) and np.isfinite(ref)) else float("inf"))
        d["rel_rho"] = max(rels) if rels else 0.0; ok = ok and d["rel_rho"] <= 1e-5
    return dict(ok=bool(ok), **d)


# =============================================================================================== 8. Joerger-Pervan statistic and its algebraic relation to the NIS (design 4.6, review N1)
def kalman_update_algebra(P, H, V, nu):
    """[4.6] one linear Kalman update with innovation nu, S = H P H' + V, K = P H' S^-1.  Returns dict with: nis = nu' S^-1 nu, r = (I - HK) nu (post-update residual),
    r_formula = V S^-1 nu, J = r' V^-1 r (Joerger-Pervan weight), dx = K nu, corr = dx' P^-1 dx (state-correction term), nis_resid = r' (V S^-1 V)^-1 r (residual weighted with its own
    covariance).  Identities (exact for this single update): r == V S^-1 nu;  nis == nis_resid;  nis == J + corr."""
    S = H @ P @ H.T + V; Si = np.linalg.inv(S); K = P @ H.T @ Si
    r = (np.eye(H.shape[0]) - H @ K) @ nu; dx = K @ nu
    Vi = np.linalg.inv(V)
    return dict(S=S, nis=float(nu @ Si @ nu), r=r, r_formula=V @ Si @ nu, J=float(r @ Vi @ r), dx=dx, corr=float(dx @ np.linalg.solve(P, dx)),
                nis_resid=float(r @ np.linalg.inv(V @ Si @ V) @ r))


# =============================================================================================== 9. mechanism (design 5)
def mech_D(rho0, trR_cal):
    """[5.2] conversion denominator D = (1 + rho0) tr(R_p)_EN / 2 (m^2 per NIS unit); trR_cal = tr(R_p)_EN of the cal setting (rv = 1) read from the runs (`trR_cal_from_runs`)."""
    return (1.0 + rho0) * trR_cal / 2.0


def trR_cal_from_runs(runs):
    """tr(R_p)_EN at rv = 1: median over runs of trRp_EN / rv (every run stores its own)."""
    v = [r["trRp"] / r["rv"] for r in runs if r.get("trRp") is not None and r.get("rv")]
    return float(np.median(v)) if v else float("nan")


def rho0_from_runs(runs):
    """[5.2] rho0: run median (already in r['mech']['rho']) -> median within drive -> median over drives, over calibration-group baseline runs (no fault cell is used)."""
    by = defaultdict(list)
    for r in runs:
        v = _f(r.get("mech", {}).get("rho"))
        if np.isfinite(v):
            by[r["drive"]].append(v)
    if not by:
        return float("nan")
    return float(np.median([np.median(v) for v in by.values()]))


def mech_world_table(idx, label, rho0, trR_cal, setting="cal", group="fault"):
    """[5.3] per-world quantities of one level (fault run minus same-world cal baseline run), in the level's window W.  Returns dict of aligned arrays:
    d, s, g, obs (dNIS), de2, dnn, dne, dnu2, nis_base, rho_base, rho_fault, pred1, pred2, predR (NaN unless rscale), t_noise (= d mean|n|^2 / D), t_cross (= -2 d mean(n.e) / D)."""
    win = window_of(label); D = mech_D(rho0, trR_cal); cls = CLASS_OF.get(label, label.split(":")[0])
    rows = []
    for r in idx.runs_of(label, setting, group):
        b = idx.rec.get(("base", setting, r["drive"], r["seed"]))
        if b is None or b.get("failed"):
            continue
        xf, xb = r["x"][win]["nis"], b["x"][win]["nis"]; mf, mb = r["mech"][win], b["mech"][win]
        rf, rb = r["mech"].get("rho", np.nan), b["mech"].get("rho", np.nan)
        vals = [xf - xb, mf["e2"] - mb["e2"], mf["nn2"] - mb["nn2"], mf["ne"] - mb["ne"], mf["nu2"] - mb["nu2"], xb, rb, rf]
        if not np.all(np.isfinite(vals)):
            continue
        rows.append((idx.di[r["drive"]], r["seed"], idx.gi.get(r.get("donor"), -1), *vals))
    cols = ["d", "s", "g", "obs", "de2", "dnn", "dne", "dnu2", "nis_base", "rho_base", "rho_fault"]
    T = {c: np.array([row[i] for row in rows], float if i > 2 else int) for i, c in enumerate(cols)}
    if not rows:
        T = {c: np.zeros(0) for c in cols}
    T["pred1"] = T["de2"] / D
    T["pred2"] = T["pred1"] + T["nis_base"] * ((1 + T["rho_base"]) / (1 + T["rho_fault"]) - 1)
    if cls == "rscale":
        s = float(label.split(":")[1])
        T["predR"] = T["nis_base"] * ((rho0 + s ** 2) / (rho0 + 1.0) - 1.0)
    else:
        T["predR"] = np.full(len(T["obs"]), np.nan)
    T["t_noise"] = T["dnn"] / D; T["t_cross"] = -2.0 * T["dne"] / D; T["t_e2"] = T["de2"] / D
    return T


def _tv(T, key):
    return Vec(T["d"].astype(int), T["s"].astype(int), T["g"].astype(int), np.asarray(T[key], float))


def mech_tol(sigma_ref, obs):
    """[5.4] tol(l) = max(0.1 sigma_ref, 0.25 |obs(l)|); computed once on the full sample, not re-computed in bootstrap replicates."""
    return max(MECH_TOL_FLOOR * sigma_ref, MECH_TOL_REL * abs(obs))


def mech_agreement(T, pred_key, sigma_ref, obs_full, nD, hyp, level_no, B=BOOT_B):
    """[5.4] agreement of a prediction with the observation: the 95 % drive-cluster interval of (pred - obs) (both recomputed on every resample) lies inside [-tol, +tol].
    pred_key in {'pred1', 'pred2', 'predR', 'zero'}.  Returns dict(diff, lo, hi, tol, agree, kind) with kind 'floor' (|obs| < 0.4 sigma_ref: only says 'the prediction is also small')
    or 'proportional'."""
    if len(T["obs"]) == 0:
        return dict(diff=np.nan, lo=np.nan, hi=np.nan, tol=np.nan, agree=False, kind="n/a", n=0)
    pred = np.zeros(len(T["obs"])) if pred_key == "zero" else T[pred_key]
    v = Vec(T["d"].astype(int), T["s"].astype(int), T["g"].astype(int), pred - T["obs"])
    tol = mech_tol(sigma_ref, obs_full); diff = mean_of_drive_means(v, nD)
    lo, hi = (np.nan, np.nan)
    if B:
        M = count_matrix(boot_idx(hyp, level_no, nD, B), nD); lo, hi, _ = interval(boot_num(v, M))
    kind = "floor" if abs(obs_full) < 0.4 * sigma_ref else "proportional"
    return dict(diff=diff, lo=lo, hi=hi, tol=tol, agree=in_closed_interval(lo, hi, tol), kind=kind, n=int(len(v)))


def mech_scatter_stats(pred_vecs, obs_vecs, nD, hyp=HYP_NO["mech"], B=BOOT_B):
    """[5.4] Spearman correlation of pred vs obs over levels and the OLS regression of asinh(obs/c) on asinh(pred/c) (c = 0.03): point estimates and drive-cluster 95 % intervals
    (every resample recomputes the per-level drive means of pred and obs).  pred_vecs / obs_vecs: lists of Vec (one per level, same level order)."""
    L = len(obs_vecs)
    def point(P, O):
        r = _st.spearmanr(P, O)[0] if L >= 3 and np.ptp(P) > 0 and np.ptp(O) > 0 else float("nan")
        px, py = np.arcsinh(P / MECH_ASINH_C), np.arcsinh(O / MECH_ASINH_C)
        vx = px.var()
        slope = float(((px - px.mean()) * (py - py.mean())).mean() / vx) if vx > 0 else float("nan")
        return float(r), slope, float(py.mean() - slope * px.mean()) if np.isfinite(slope) else float("nan")
    P0 = np.array([mean_of_drive_means(v, nD) for v in pred_vecs]); O0 = np.array([mean_of_drive_means(v, nD) for v in obs_vecs])
    ok = np.isfinite(P0) & np.isfinite(O0)
    rho, slope, icpt = point(P0[ok], O0[ok]) if ok.sum() >= 3 else (np.nan,) * 3
    out = dict(spearman=rho, slope=slope, intercept=icpt, n_levels=int(ok.sum()))
    if B and ok.sum() >= 3:
        M = count_matrix(boot_idx(hyp, 0, nD, B), nD)
        PR = np.stack([boot_num(v, M) for v, o in zip(pred_vecs, ok) if o], 1); OR = np.stack([boot_num(v, M) for v, o in zip(obs_vecs, ok) if o], 1)
        good = np.isfinite(PR).all(1) & np.isfinite(OR).all(1); PR, OR = PR[good], OR[good]
        rp, ro = _st.rankdata(PR, axis=1), _st.rankdata(OR, axis=1)
        rp -= rp.mean(1, keepdims=True); ro -= ro.mean(1, keepdims=True)
        with np.errstate(invalid="ignore", divide="ignore"):
            sp = (rp * ro).sum(1) / np.sqrt((rp ** 2).sum(1) * (ro ** 2).sum(1))
        px, py = np.arcsinh(PR / MECH_ASINH_C), np.arcsinh(OR / MECH_ASINH_C)
        pxc, pyc = px - px.mean(1, keepdims=True), py - py.mean(1, keepdims=True)
        with np.errstate(invalid="ignore", divide="ignore"):
            sl = (pxc * pyc).sum(1) / (pxc ** 2).sum(1)
        ic = py.mean(1) - sl * px.mean(1)
        out.update(spearman_ci=interval(sp)[:2], slope_ci=interval(sl)[:2], intercept_ci=interval(ic)[:2])
    return out


def h6_verdict(fit2_levels, zero_agree, pred2_agree, rscale_match):
    """[6.2 H6] M* = levels of the Pred-2 fit group (19) at which the ZERO prediction does NOT agree.  If |M*| < 4 -> 'no discrimination'.  Else Pred-2 must agree in >= 80 % of M*.
    M-R: the Pred-R outcome (agree / not) matches the registered expectation at >= 3 of the 4 rscale levels.  Inputs: dicts level -> bool."""
    mstar = [lb for lb in fit2_levels if lb in zero_agree and not zero_agree[lb]]
    n = len(mstar)
    if n < MECH_MIN_STAR:
        mstar_v = "NO DISCRIMINATION (fewer than 4 levels where the zero prediction fails): do not write a mechanism sentence"
        frac = float("nan")
    else:
        frac = float(np.mean([bool(pred2_agree.get(lb)) for lb in mstar]))
        mstar_v = "CONSISTENT (Pred-2 agrees at >= 80 % of M*)" if frac >= MECH_FRAC - 1e-12 else "NOT CONSISTENT (Pred-2 agrees at < 80 % of M*)"
    mr_n = sum(1 for lb, exp in PREDR_EXPECT_AGREE.items() if lb in rscale_match and bool(rscale_match[lb]) == exp)
    mr_v = "PASS" if mr_n >= MECH_MR_MIN else "FAIL"
    return dict(mstar=mstar, n_mstar=n, frac=frac, mstar_verdict=mstar_v, mr_n=mr_n, mr_verdict=mr_v)


# =============================================================================================== 10. forks: error growth with outage length T (design 5.6)
def fork_pairs(fault_arr, base_arr, cols):
    """[2.4 (b), 5.6] matched forks: for every fault fork the base fork with the nearest t_abs; match iff |dt_abs| < 0.002 s.  Returns (idx_fault, idx_base)."""
    ix = {c: i for i, c in enumerate(cols)}
    if "t_abs" not in ix or not len(fault_arr) or not len(base_arr):
        return np.zeros(0, int), np.zeros(0, int)
    tf, tb = np.asarray(fault_arr[:, ix["t_abs"]], float), np.asarray(base_arr[:, ix["t_abs"]], float)
    order = np.argsort(tb); tbs = tb[order]
    pos = np.clip(np.searchsorted(tbs, tf), 1, len(tbs) - 1) if len(tbs) > 1 else np.zeros(len(tf), int)
    cand = np.stack([order[np.clip(pos - 1, 0, len(tbs) - 1)], order[np.clip(pos, 0, len(tbs) - 1)]], 1)
    dist = np.abs(tb[cand] - tf[:, None]); pick = np.argmin(dist, 1)
    j = cand[np.arange(len(tf)), pick]; ok = dist[np.arange(len(tf)), pick] < T_ABS_TOL
    return np.where(ok)[0], j[ok]


def fork_growth_world(fault_arr, base_arr, cols, in_eff_only=False):
    """[5.6] per world: matched fork count, mean over matched forks of err_T^2(fault) - err_T^2(base) per T, the mean ratio trP_T / err_T^2 of the FAULT run's forks, and the same for the
    base.  Returns dict(n_match, d_err2 {T: value}, ratio_fault {T}, ratio_base {T})."""
    ix = {c: i for i, c in enumerate(cols)}; i_f, i_b = fork_pairs(fault_arr, base_arr, cols)
    if in_eff_only and len(i_f):                    # [5.6] variant: only forks inside the fault-effective window (in_eff = 1 of the fault run)
        keep = np.asarray(fault_arr[i_f, ix["in_eff"]], float) == 1.0; i_f, i_b = i_f[keep], i_b[keep]
    out = dict(n_match=int(len(i_f)), d_err2={}, ratio_fault={}, ratio_base={}, err2_fault={}, err2_base={})
    for T in KEEP_T:
        ef = np.asarray(fault_arr[i_f, ix[f"err{T}"]], float) ** 2 if len(i_f) else np.zeros(0)
        eb = np.asarray(base_arr[i_b, ix[f"err{T}"]], float) ** 2 if len(i_b) else np.zeros(0)
        ok = np.isfinite(ef) & np.isfinite(eb)
        out["d_err2"][T] = float((ef - eb)[ok].mean()) if ok.any() else float("nan")
        out["err2_fault"][T] = float(ef[ok].mean()) if ok.any() else float("nan"); out["err2_base"][T] = float(eb[ok].mean()) if ok.any() else float("nan")
        for key, arr, ii, e2 in (("ratio_fault", fault_arr, i_f, ef), ("ratio_base", base_arr, i_b, eb)):
            if f"trP{T}" in ix and len(ii):
                tp = np.asarray(arr[ii, ix[f"trP{T}"]], float); okk = np.isfinite(tp) & np.isfinite(e2) & (e2 >= 0)
                out[key][T] = float(tp[okk].mean() / e2[okk].mean()) if okk.any() and e2[okk].mean() > 0 else float("nan")
            else:
                out[key][T] = float("nan")
    return out


def loglog_slope(Ts, vals):
    """[5.6] OLS slope of ln(value) on ln(T); NaN ('not estimable') if any value <= 0 or not finite."""
    Ts = np.asarray(Ts, float); v = np.asarray(vals, float)
    if not np.all(np.isfinite(v)) or np.any(v <= 0) or len(v) < 2:
        return float("nan")
    x, y = np.log(Ts), np.log(v)
    return float(((x - x.mean()) * (y - y.mean())).sum() / ((x - x.mean()) ** 2).sum())


SLOPE_TS = (5, 10, 20, 30, 45, 60)                  # [5.6] log-slope range (T = 1, 2 listed separately)


def growth_summary(per_T_vecs, nD, hyp, level_no, B=BOOT_B):
    """[5.6] curve of one level.  per_T_vecs: {T: Vec of per-world d_err2}.  Returns, per T, the mean of drive means with its drive-cluster 95 % interval and the median over drives of
    drive means, and the log-slope over SLOPE_TS with its interval from the estimable resamples plus the share of non-estimable resamples."""
    out = dict(T={}, slope=float("nan"))
    M = count_matrix(boot_idx(hyp, level_no, nD, B), nD) if B else None
    reps = {}
    for T, v in per_T_vecs.items():
        m, _ = drive_mean_vec(v, nD); mm = float(np.nanmean(m)) if np.isfinite(m).any() else float("nan")
        med = float(np.nanmedian(m)) if np.isfinite(m).any() else float("nan")
        ci = (np.nan, np.nan)
        if B and len(v):
            reps[T] = boot_num(v, M); ci = interval(reps[T])[:2]
        out["T"][T] = dict(mean=mm, median=med, ci=ci, n_worlds=int(len(v)))
    if all(T in per_T_vecs for T in SLOPE_TS):
        out["slope"] = loglog_slope(SLOPE_TS, [out["T"][T]["mean"] for T in SLOPE_TS])
        if B and all(T in reps for T in SLOPE_TS):
            Rm = np.stack([reps[T] for T in SLOPE_TS], 1); sl = np.array([loglog_slope(SLOPE_TS, r) for r in Rm])
            out["slope_ci"] = interval(sl)[:2]; out["slope_not_estimable"] = float(np.mean(~np.isfinite(sl)))
    return out


# =============================================================================================== 11. gates and mechanical verdicts (design 6)
DRIVES = ("2020-05-14-US-MTV-1", "2020-05-14-US-MTV-2", "2020-05-21-US-MTV-1", "2020-05-21-US-MTV-2", "2020-05-29-US-MTV-1", "2020-05-29-US-MTV-2",
          "2020-06-04-US-MTV-1", "2020-06-05-US-MTV-1", "2020-06-05-US-MTV-2", "2020-06-11-US-MTV-1", "2020-07-08-US-MTV-1", "2020-07-17-US-MTV-1",
          "2020-07-17-US-MTV-2", "2020-08-03-US-MTV-1", "2020-08-06-US-MTV-2", "2020-09-04-US-SF-1", "2020-09-04-US-SF-2")      # [2.1] the 17 registered drives (keys of toff.json)
BASE_SETTINGS = ("cal", "cons", "rstar", "cal_ng", "rstar_ng")


def expected_cells(kind):
    """[2.3, 6.1 V0] set of (label, setting) cells a world must have.  kind 'fault' (100 cells = run-1 plan_formal's 85 + 15 new) or 'base' (6 cells: base at the five R settings + rfix)."""
    if kind == "base":
        return {("base", s) for s in BASE_SETTINGS} | {("base", "rfix")}
    cells = {("base", s) for s in BASE_SETTINGS}
    for cls, (_, vals) in FAULT_GRID.items():
        for i, v in enumerate(vals):
            lb = f"{cls}:{v:g}"; cells.add((lb, "cal"))
            if i >= len(vals) - 2:
                cells.add((lb, "rstar"))
            if i == len(vals) - 1:
                cells.add((lb, "cons"))
            if cls in ("rscale", "lever"):
                cells.add((lb, "cal_ng"))
                if i >= len(vals) - 2:
                    cells.add((lb, "rstar_ng"))
    for lb in ("qscale:0.1", "qscale:0.3"):
        cells |= {(lb, "cons"), (lb, "rstar")}
    cells.add(("delay:0.001", "cal"))
    cells.add(("base", "rfix")); cells |= {(lb, "rfix") for lb in H2_LEVELS}
    cells |= {("biasdrift_late:6", "cal"), ("biasdrift_late:16", "cal")}
    return cells


def v0_completeness(runs, cfg=None, drives=DRIVES):
    """[6.1 V0] every registered world must be present with all its cells (a cell whose initialisation failed counts as present).  Fault worlds: drives x fault seeds, 100 cells each;
    baseline-only worlds: drives x (calibration + validation seeds), 6 cells each.  Returns dict(ok, n_fault_expected, n_base_expected, missing_worlds, missing_cells (first 50))."""
    cfg = dict(fault=FAULT_SEEDS, cal=CAL_SEEDS, val=VAL_SEEDS) if cfg is None else cfg
    have = defaultdict(set)
    for r in runs:
        have[(r["drive"], r["seed"])].add((r["label"], r["setting"]))
    exp_f, exp_b = expected_cells("fault"), expected_cells("base")
    miss_w, miss_c = [], []
    for d in drives:
        for s in cfg["fault"]:
            if (d, s) not in have:
                miss_w.append((d, s)); continue
            miss_c += [(d, s, *c) for c in sorted(exp_f - have[(d, s)])]
        for s in tuple(cfg["cal"]) + tuple(cfg["val"]):
            if (d, s) not in have:
                miss_w.append((d, s)); continue
            miss_c += [(d, s, *c) for c in sorted(exp_b - have[(d, s)])]
    n_fault = len(drives) * len(cfg["fault"]); n_base = len(drives) * (len(cfg["cal"]) + len(cfg["val"]))
    return dict(ok=not miss_w and not miss_c, n_fault_expected=n_fault, n_base_expected=n_base, n_cells_fault=len(exp_f), n_cells_base=len(exp_b),
                missing_worlds=miss_w, n_missing_cells=len(miss_c), missing_cells=miss_c[:50])


def v3_baseline(idx):
    """[6.1 V3] all fault-free cal runs (calibration + validation groups + the fault worlds' baselines): drive-clustered mean coverage at T=30 in [0.70, 0.99], mean position NIS (window init)
    in [0.3, 3.0], initialisation pass rate in [0.95, 1.00].  The pass rate is the share of attempted base@cal worlds whose init was accepted (failed cells count as not passed)."""
    allruns = [r for (lb, st, d, s), r in idx.rec.items() if lb == "base" and st == "cal"]
    ok = [r for r in allruns if not r.get("failed") and r.get("accepted")]
    rate = len(ok) / len(allruns) if allruns else float("nan")
    by = defaultdict(list); nis = []
    for r in ok:
        if (r["drive"], r["seed"]) not in idx.A3:
            continue
        c = (r.get("cov") or {}).get(30, (r.get("cov") or {}).get("30", np.nan))
        if np.isfinite(c):
            by[r["drive"]].append(c)
        v = r.get("x", {}).get("init", {}).get("nis", np.nan)
        if np.isfinite(v):
            nis.append(v)
    cov30 = float(delta_drive_means(by).mean()) if by else float("nan"); mnis = float(np.mean(nis)) if nis else float("nan")
    inr = lambda v, b: bool(np.isfinite(v) and b[0] <= v <= b[1])
    return dict(n_runs=len(allruns), n_analysed=len(nis), cov30=cov30, nis=mnis, init_rate=rate, cov30_ok=inr(cov30, V3_COV30), nis_ok=inr(mnis, V3_NIS),
                init_ok=inr(rate, V3_INIT), ok=inr(cov30, V3_COV30) and inr(mnis, V3_NIS) and inr(rate, V3_INIT))


def delta_tests(idx, labelsT, setting="cal", group="fault"):
    """[3.1] one-sided t tests (df = n_drives - 1) of the drive-level mean Delta_T against H0: mean >= -0.10 for each (label, T), with Holm over the given family (m = len(labelsT)).
    Returns list of dicts in input order: label, T, mean, se, t, p, p_holm, reject, n_drives, n_worlds."""
    rows = []
    for lb, T in labelsT:
        dd = idx.delta_cov(lb, setting, T, group); dm = delta_drive_means(dd)
        mean, se, t, p = one_sided_t(dm)
        rows.append(dict(label=lb, T=T, mean=mean, se=se, t=t, p=p, n_drives=int(np.isfinite(dm).sum()), n_worlds=int(sum(len(v) for v in dd.values()))))
    adj, rej = holm([r["p"] if np.isfinite(r["p"]) else 1.0 for r in rows]) if rows else ([], [])
    for r, a, j in zip(rows, adj, rej):
        r["p_holm"] = float(a); r["reject"] = bool(j)
    return rows


def h1_verdict(tests):
    """[6.2 H1] reproduced iff >= 7 of the 8 run-1-rejected hypotheses are rejected again; run-1-unrejected ones rejected in R2 are listed (not a failure)."""
    rej = {(t["label"], t["T"]): t["reject"] for t in tests}
    n = sum(1 for k in H1_RUN1_REJECTED if rej.get(k))
    new = sorted(k for k, v in rej.items() if v and k not in H1_RUN1_REJECTED)
    return dict(n_reproduced=n, of=len(H1_RUN1_REJECTED), verdict="REPRODUCED" if n >= H1_MIN_REPRO else "NOT REPRODUCED", newly_rejected=new,
                lost=[k for k in H1_RUN1_REJECTED if not rej.get(k)])


def h2_level(delta30_point, holm_reject, small_d1, ub_main, ub_10, v4_a, v5_ok):
    """[6.2 H2, 6.5] one level, three states.  (i) harm: Delta_30 point <= -0.10 AND Holm-rejected (m = 7); (ii) no movement: d (D1) interval inside [-0.2, +0.2]; (iii) detector a invisible:
    one-sided 95 % upper bound < 0.4 AND the same with nominal-10 % thresholds < 0.4.
    status 'rule_not_met': (i) or (ii) fails, or (iii) is judged and fails.  status 'not_judged': (i) and (ii) hold but (iii) cannot be judged -- V4 of detector a failed (iii is None), an upper
    bound is not estimable (iii is None), or V5 failed -- never written as a negative result.  status 'HI': all hold and V5 passes."""
    c1 = bool(np.isfinite(delta30_point) and delta30_point <= HARM and holm_reject)
    c2 = bool(small_d1)
    c3 = None if (not v4_a or not (np.isfinite(ub_main) and np.isfinite(ub_10))) else bool(invisible(ub_main) and invisible(ub_10))
    if not (c1 and c2):
        status, state = "rule_not_met", "not HI (rule not met)"
    elif c3 is None:
        status, state = "not_judged", ("not judged (V4 of detector a failed)" if not v4_a else "not judged (upper bound not estimable)")
    elif not v5_ok:
        status, state = "not_judged", "not judged (V5 failed)"
    elif not c3:
        status, state = "rule_not_met", "not HI (rule not met)"
    else:
        status, state = "HI", "HI"
    return dict(i=c1, ii=c2, iii=c3, HI=status == "HI", status=status, state=state)


def h2_families(levels):
    """[6.2 H2, 6.5] family: 'satisfies' iff all its levels are HI; 'rule_not_met' iff some level's rule is not met; otherwise 'not_judged' (some level could not be judged because a gate failed).
    Headline 'four classes': HOLDS iff all four families satisfy; DOES NOT HOLD iff at least one family has rule_not_met; NOT ESTABLISHED (cannot be claimed, thresholds not valid;
    not a negative result) otherwise.  A level record without 'status' is read from its 'HI' flag."""
    def lvl(lb):
        r = levels.get(lb, {})
        return r.get("status") or ("HI" if r.get("HI") else "rule_not_met")
    fam = {}
    for name, lbs in H2_FAMILIES.items():
        sts = [lvl(lb) for lb in lbs]
        fam[name] = "satisfies" if all(x == "HI" for x in sts) else ("rule_not_met" if any(x == "rule_not_met" for x in sts) else "not_judged")
    head = "HOLDS" if all(v == "satisfies" for v in fam.values()) else ("DOES NOT HOLD" if any(v == "rule_not_met" for v in fam.values()) else "NOT ESTABLISHED")
    return dict(families={k: v == "satisfies" for k, v in fam.items()}, family_status=fam, n_HI=sum(1 for lb in H2_LEVELS if lvl(lb) == "HI"), headline=head == "HOLDS", headline_state=head,
                confirmed=[k for k, v in fam.items() if v == "satisfies"], not_confirmed=[k for k, v in fam.items() if v != "satisfies"],
                rule_not_met=[k for k, v in fam.items() if v == "rule_not_met"], not_judged=[k for k, v in fam.items() if v == "not_judged"])


def side_agreement(power, ref, valid):
    """[6.2 H3 / H5] number of levels on the same side of 0.4 (point estimate) as the run-1 reference.  power / ref: dicts level -> power.  Returns (n_same, n_total, per-level dict)."""
    per = {lb: (seen_side(power.get(lb, float("nan"))) == seen_side(ref[lb])) if np.isfinite(power.get(lb, float("nan"))) else False for lb in ref}
    return sum(per.values()), len(ref), per


def h3_verdict(power_b, v4_b):
    n, tot, per = side_agreement(power_b, H3_RUN1, v4_b)
    if not v4_b:
        return dict(n_same=n, of=tot, per=per, verdict="INVALID (V4 of detector b failed)")
    return dict(n_same=n, of=tot, per=per, verdict="REPRODUCED" if n >= H3_MIN_SAME else "NOT REPRODUCED")


def h5_verdict(power_d, v4_d):
    """[6.2 H5] holds iff V4 of detector d passes AND >= 9 of 11 levels are on the same side of 0.4 as the run-1 reference (6-seed-threshold recipe)."""
    n, tot, per = side_agreement(power_d, H5_RUN1, v4_d)
    if not v4_d:
        return dict(n_same=n, of=tot, per=per, verdict="INVALID (V4 of detector d failed: H5 cannot hold on invalid thresholds; this is not a negative result)")
    return dict(n_same=n, of=tot, per=per, verdict="HOLDS" if n >= H5_MIN_SAME else "DOES NOT HOLD")


def vote_verdict(delta_d, min_votes, positive_name, negative_name):
    """[6.2 H8 / H9] votes by level: delta_d = {level: (point, lo, hi)}.  A vote counts only if |point| >= 0.05.  `positive` = interval entirely > 0, `negative` = entirely < 0.
    Returns dict(n_pos, n_neg, verdict, per)."""
    per = {}
    for lb, (pt, lo, hi) in delta_d.items():
        big = bool(np.isfinite(pt) and abs(pt) >= MIN_DELTA_D - 1e-12)
        per[lb] = "positive" if (big and np.isfinite(lo) and lo > 0) else ("negative" if (big and np.isfinite(hi) and hi < 0) else "no vote")
    npos = sum(1 for v in per.values() if v == "positive"); nneg = sum(1 for v in per.values() if v == "negative")
    verdict = positive_name if npos >= min_votes else (negative_name if nneg >= min_votes else "NO CONSISTENT DIRECTION")
    return dict(n_pos=npos, n_neg=nneg, verdict=verdict, per=per)


def h8_verdict(delta_d):
    """[6.2 H8] 'R too large makes position NIS blunter': SUPPORTED iff >= 4 of 5 levels have the interval of d_cons - d_cal entirely < 0 (and |point| >= 0.05); REFUTED iff >= 4 entirely > 0."""
    return vote_verdict(delta_d, H8_MIN_VOTES, "REFUTED", "SUPPORTED")


def h9_verdict(delta_d):
    """[6.2 H9] 'more sensitive' iff >= 5 of 7 levels have d_rfix - d_cal entirely > 0 (|point| >= 0.05); 'blunter' iff >= 5 entirely < 0."""
    return vote_verdict(delta_d, H9_MIN_VOTES, "MORE SENSITIVE", "BLUNTER")


def v5_gate(d_lower, a_power):
    """[6.1 V5] positive controls.  d_lower: {level: lower end of the D1 interval} must be > 0.2 for R x1.5, x2.5, x4, lever 8, lever 16.  a_power: {level: point power of detector a (two-sided)}
    must be >= 0.8 for R x1.5 and x4.  Returns dict(d_ok, a_ok, ok)."""
    d_ok = all(np.isfinite(d_lower.get(lb, np.nan)) and d_lower[lb] > V5_D_LOWER for lb in POS_CONTROL_D)
    a_ok = all(np.isfinite(a_power.get(lb, np.nan)) and a_power[lb] >= V5_POWER for lb in POS_CONTROL_A)
    return dict(d_ok=d_ok, a_ok=a_ok, ok=d_ok and a_ok, d_lower={lb: d_lower.get(lb) for lb in POS_CONTROL_D}, a_power={lb: a_power.get(lb) for lb in POS_CONTROL_A})


def p1_verdict(h2_i):
    """[6.4 P1] reproduced iff H2 condition (i) holds at >= 6 of the 7 levels."""
    n = sum(1 for lb in H2_LEVELS if h2_i.get(lb))
    return dict(n=n, verdict="REPRODUCED" if n >= P1_MIN else "NOT REPRODUCED")


def p2_verdict(power_b, v4_b):
    """[6.4 P2] paired detector b power < 0.4 (point) at all 7 H2 levels."""
    if not v4_b:
        return dict(verdict="INVALID (V4 of detector b failed)", n_seen=None)
    n = sum(1 for lb in H2_LEVELS if seen_side(power_b.get(lb, float("nan"))))
    return dict(n_seen=n, verdict="REPRODUCED" if n == 0 else "NOT REPRODUCED")


def p3_verdict(power_a, power_b, v4_a, v4_b):
    """[6.4 P3] R x1.5, x2.5, x4: power of detector a AND detector b all >= 0.8."""
    if not (v4_a and v4_b):
        return dict(verdict="INVALID (V4 of detector a or b failed)")
    lv = ("rscale:1.5", "rscale:2.5", "rscale:4")
    ok = all(np.isfinite(power_a.get(l, np.nan)) and power_a[l] >= V5_POWER and np.isfinite(power_b.get(l, np.nan)) and power_b[l] >= V5_POWER for l in lv)
    return dict(verdict="REPRODUCED" if ok else "NOT REPRODUCED")


def p4_verdict(f2):
    """[6.4 P4] run 1: the registered prediction (absorbed << visible, CI upper bound < 0) failed.  'Reproduced' iff the prediction is NOT supported now (hi >= 0).  F2 not estimable (no absorbed or
    no visible class among the H1-rejected classes) is 'not available', never 'reproduced'."""
    hi = f2.get("hi", np.nan)
    if not np.isfinite(hi):
        return dict(prediction_supported=None, verdict="NOT AVAILABLE (F2 not estimable: no absorbed or no visible class among the H1-rejected classes)")
    supported = bool(hi < 0)
    return dict(prediction_supported=supported, verdict="NOT REPRODUCED (prediction supported)" if supported else "REPRODUCED (prediction not supported)")


def p5_verdict(h1_tests):
    """[6.4 P5] lever 16 and offset 16: Delta_10 rejected in H1 and the Delta_30 point estimate > -0.10."""
    t = {(x["label"], x["T"]): x for x in h1_tests}
    ok = all(t.get((lb, 10), {}).get("reject") and np.isfinite(t.get((lb, 30), {}).get("mean", np.nan)) and t[(lb, 30)]["mean"] > HARM for lb in ("lever:16", "offset:16"))
    return dict(verdict="REPRODUCED" if ok else "NOT REPRODUCED")


def p8_verdict(power_a_r05, delta30_r05, v4_a):
    """[6.4 P8] R x0.5: detector a two-sided power >= 0.4 and Delta_30 point estimate > -0.10."""
    if not v4_a:
        return dict(verdict="INVALID (V4 of detector a failed)")
    ok = bool(np.isfinite(power_a_r05) and power_a_r05 >= SEEN and np.isfinite(delta30_r05) and delta30_r05 > HARM)
    return dict(verdict="REPRODUCED" if ok else "NOT REPRODUCED")


def p9_verdict(v3):
    """[6.4 P9] fault-free baseline: T=30 coverage in [0.88, 0.96] and mean NIS in [1.1, 1.45] (descriptive reasonable range); outside = 'baseline changed' (does not block)."""
    ok = bool(np.isfinite(v3["cov30"]) and P9_COV30[0] <= v3["cov30"] <= P9_COV30[1] and np.isfinite(v3["nis"]) and P9_NIS[0] <= v3["nis"] <= P9_NIS[1])
    return dict(verdict="REPRODUCED" if ok else "NOT REPRODUCED (baseline changed; does not block)", cov30=v3["cov30"], nis=v3["nis"])


# ---- P6: classification stability (taxonomy_sensitivity of run 1, re-implemented with the same 18 settings) ------------------------------
HARM_CUTS = (-0.05, -0.10, -0.15); VIS_CUTS = (0.2, 0.4, 0.6); THRESHOLD_KINDS = ("pooled", "donor"); _EPS = 1e-9


def quadrant(delta, power, harm_cut, vis_cut):
    """[6.4 P6] harmful iff delta <= harm_cut (+eps), visible iff power >= vis_cut (-eps); returns e.g. 'harmful & invisible'."""
    return ("harmful" if delta <= harm_cut + _EPS else "not harmful") + " & " + ("visible" if power >= vis_cut - _EPS else "invisible")


def stability(delta, power_pooled, power_donor):
    """[6.4 P6] the same (cell, T) under the 18 settings (3 harm cut-offs x 3 visibility cut-offs x {pooled, within-donor} thresholds).  Returns (modal quadrant, n_modal, n_total, 'stable'|'boundary')."""
    from collections import Counter
    pw = {"pooled": power_pooled, "donor": power_donor}
    asg = [quadrant(delta, pw[k], h, v) for h in HARM_CUTS for v in VIS_CUTS for k in THRESHOLD_KINDS]
    modal, n_modal = Counter(asg).most_common(1)[0]
    return modal, n_modal, len(asg), ("stable" if n_modal == len(asg) else "boundary")


def p6_verdict(cases):
    """[6.4 P6] cases: {(label, T): (delta, power_pooled, power_donor)}.  The 15 run-1 stable harmful-and-invisible cases (offset excluded) must be stable H-I again in >= 12.
    Totals (stable / boundary over all cases) are reported, not judged."""
    res = {k: stability(*v) for k, v in cases.items()}
    n_stable = sum(1 for v in res.values() if v[3] == "stable"); n_bound = len(res) - n_stable
    keep = [k for k in P6_RUN1_STABLE_HI if k in res and res[k][3] == "stable" and res[k][0] == "harmful & invisible"]
    return dict(n_cases=len(res), n_stable=n_stable, n_boundary=n_bound, n_keep=len(keep), of=len(P6_RUN1_STABLE_HI), kept=keep,
                verdict="REPRODUCED" if len(keep) >= P6_MIN else "NOT REPRODUCED", per=res)


# ---- V6: donor main effect (descriptive) ---------------------------------------------------------------------------------------------
def drop_one_F(y, factors, target):
    """[6.1 V6] additive OLS y ~ sum of factors (dummy coding, intercept), type II (drop-one) F test of `target`: F = ((RSS_red - RSS_full)/df_target) / (RSS_full/df_res).
    factors: dict name -> label array.  Returns dict(F, df1, df2, p)."""
    y = np.asarray(y, float)
    def design(names):
        cols = [np.ones((len(y), 1))]
        for nm in names:
            lab = np.asarray(factors[nm]); levels = sorted(set(lab.tolist()))
            cols.append(np.stack([(lab == l).astype(float) for l in levels[1:]], 1) if len(levels) > 1 else np.zeros((len(y), 0)))
        return np.hstack(cols)
    def rss_rank(X):
        beta = np.linalg.lstsq(X, y, rcond=None)[0]; r = y - X @ beta
        return float(r @ r), int(np.linalg.matrix_rank(X))
    Xf = design(list(factors)); Xr = design([n for n in factors if n != target])
    rf, kf = rss_rank(Xf); rr, kr = rss_rank(Xr)
    df1, df2 = kf - kr, len(y) - kf
    if df1 <= 0 or df2 <= 0 or rf <= 0:
        return dict(F=float("nan"), df1=df1, df2=df2, p=float("nan"))
    F = ((rr - rf) / df1) / (rf / df2)
    return dict(F=float(F), df1=int(df1), df2=int(df2), p=float(_st.f.sf(F, df1, df2)))


# =============================================================================================== 12. sanitising helpers for JSON
def jsonable(o):
    """Recursively convert numpy / tuple / NaN to plain JSON (NaN, inf -> null; tuple keys -> 'a|b' strings)."""
    if isinstance(o, dict):
        return {("|".join(map(str, k)) if isinstance(k, tuple) else str(k)): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o
