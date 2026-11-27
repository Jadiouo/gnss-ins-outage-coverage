"""C2 analysis: detector thresholds (5 % false alarm on the fault-free baseline), paired coverage deltas, drive-cluster statistics.
All statistics treat the DRIVE as the cluster (17 trajectories); (drive, seed) runs are never counted as independent samples.
Pre-registration: research/phase3/stage4/C2_DESIGN.md."""
import json
from collections import defaultdict

import numpy as np
from scipy import stats

DETECTORS = ("nis", "along", "corr")          # NIS mean, along-track normalised innovation mean, corr(NIS, speed)
MODES = ("up", "dn", "two")
BREAK_DROP = 0.10                              # "bound broken": drive-clustered mean coverage drop at T=30 s >= 0.10
ALPHA_FA = 0.05


def read_jsonl(paths):
    out = []
    for p in paths:
        with open(p) as f:
            out += [json.loads(l) for l in f if l.strip()]
    return out


def eff_window(cls):
    return "bias" if cls == "biasdrift" else "init"


def stat(cell, det, win=None):
    """Detector statistic of a cell, computed in the post-fault window `win` ('init' or 'bias'; default = the window of the cell's own fault class).
    Cells written before the window split (pilot data) only have cell['stats']."""
    win = win or eff_window(cell.get("cls", "none"))
    s = cell.get("stats_win", {}).get(win) or cell["stats"]
    return {"nis": s["nis_mean"], "along": s["along_mean"], "corr": s["corr_nis_speed"], "logrv": float(np.log(cell["rv"]))}[det]


def calibrate(base_cells, setting, alpha=ALPHA_FA, win="init"):
    """Thresholds from fault-free runs of one R setting: for each detector 'up' (reject if x > t), 'dn' (x < t), 'two' (x outside [lo, hi]).
    Each mode has overall false-alarm rate alpha (two-sided: alpha/2 per tail)."""
    thr = {}
    dets = DETECTORS + (("logrv",) if setting == "rstar" else ())
    for d in dets:
        x = np.array([stat(c, d, win) for c in base_cells if c["setting"] == setting and not c.get("failed")], float)
        x = x[np.isfinite(x)]
        thr[d] = dict(n=int(len(x)), up=float(np.quantile(x, 1 - alpha)), dn=float(np.quantile(x, alpha)),
                      lo=float(np.quantile(x, alpha / 2)), hi=float(np.quantile(x, 1 - alpha / 2)), med=float(np.median(x)), sd=float(x.std(ddof=1)))
    return thr


def reject(x, t, mode):
    if not np.isfinite(x):
        return False
    return {"up": x > t["up"], "dn": x < t["dn"], "two": (x < t["lo"]) or (x > t["hi"])}[mode]


def by_drive_mean(vals_by_drive):
    """dict drive -> list of per-run numbers  ->  (array of drive means, drives)."""
    ds = sorted(vals_by_drive)
    return np.array([np.nanmean(vals_by_drive[d]) for d in ds]), ds


def cluster_boot_ci(dmeans, nboot=2000, seed=0, level=0.95):
    d = np.asarray(dmeans, float); d = d[np.isfinite(d)]
    rng = np.random.default_rng(seed)
    m = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(nboot)])
    a = (1 - level) / 2
    return float(np.quantile(m, a)), float(np.quantile(m, 1 - a))


def power(cells, thr, label, setting, det, mode, win=None):
    """Drive-clustered rejection rate of detector (det, mode) for fault cell `label` at `setting`.  Returns (rate, lo, hi, n_drives)."""
    by = defaultdict(list)
    for c in cells:
        if c["label"] == label and c["setting"] == setting and not c.get("failed"):
            by[c["drive"]].append(float(reject(stat(c, det, win), thr[det], mode)))
    if not by:
        return float("nan"), float("nan"), float("nan"), 0
    dm, _ = by_drive_mean(by)
    lo, hi = cluster_boot_ci(dm)
    return float(dm.mean()), lo, hi, len(dm)


def paired_delta(cells, label, setting, T=30, base_label="base"):
    """dict drive -> list over seeds of cov_fault(T) - cov_base(T), same (drive, seed, setting).  NaN pairs dropped."""
    base = {(c["drive"], c["seed"]): c["cov"][str(T)] if str(T) in c["cov"] else c["cov"][T]
            for c in cells if c["label"] == base_label and c["setting"] == setting and not c.get("failed")}
    out = defaultdict(list)
    for c in cells:
        if c["label"] != label or c["setting"] != setting or c.get("failed"):
            continue
        k = (c["drive"], c["seed"]); cv = c["cov"].get(str(T), c["cov"].get(T))
        if k in base and np.isfinite(cv) and np.isfinite(base[k]):
            out[c["drive"]].append(cv - base[k])
    return out


def break_test(dmeans, drop=BREAK_DROP):
    """One-sided t test on drive means d_i: H0 mean(d) >= -drop (bound NOT broken) vs H1 mean(d) < -drop.  Returns (mean, se, t, p)."""
    d = np.asarray(dmeans, float); d = d[np.isfinite(d)]
    n = len(d)
    if n < 3:
        return float(d.mean()) if n else float("nan"), float("nan"), float("nan"), float("nan")
    se = d.std(ddof=1) / np.sqrt(n); t = (d.mean() + drop) / se if se > 0 else (-np.inf if d.mean() + drop < 0 else np.inf)
    return float(d.mean()), float(se), float(t), float(stats.t.cdf(t, n - 1))


def holm(p, alpha=0.05):
    """Holm step-down.  Returns (adjusted p-values array, reject flags)."""
    p = np.asarray(p, float); m = len(p); order = np.argsort(p); adj = np.empty(m); run = 0.0
    for i, j in enumerate(order):
        run = max(run, min(1.0, (m - i) * p[j])); adj[j] = run
    return adj, adj <= alpha


def variance_components(by_drive):
    """One-way random-effects ANOVA on run-level values grouped by drive (balanced or nearly): returns (sigma_between^2, sigma_within^2, n_drives, seeds_mean).
    sigma_between^2 is clipped at 0."""
    g = [np.asarray(v, float)[np.isfinite(v)] for v in by_drive.values()]; g = [x for x in g if len(x) >= 1]
    k = len(g); n_i = np.array([len(x) for x in g]); N = n_i.sum()
    if k < 2 or N <= k:
        return float("nan"), float("nan"), k, float(n_i.mean()) if k else float("nan")
    grand = np.concatenate(g).mean()
    ssw = sum(((x - x.mean()) ** 2).sum() for x in g); msw = ssw / (N - k)
    ssb = sum(len(x) * (x.mean() - grand) ** 2 for x in g); msb = ssb / (k - 1)
    n0 = (N - (n_i ** 2).sum() / N) / (k - 1)
    return float(max((msb - msw) / n0, 0.0)), float(msw), k, float(n_i.mean())


def accepted_worlds(cells):
    """(drive, seed) worlds whose fault-free baseline passed the frozen init gate (observable, no truth used).  Analysis set of the pre-registration."""
    return {(c["drive"], c["seed"]) for c in cells if c["label"] == "base" and not c.get("failed") and c["init"].get("accepted")}


def restrict(cells, worlds=None):
    worlds = accepted_worlds(cells) if worlds is None else worlds
    return [c for c in cells if (c["drive"], c["seed"]) in worlds]


# ----------------------------------------------------------------------------------------------- paired (same-world) detection power
def _thr_from(x, alpha):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2:
        return dict(n=int(len(x)), up=np.nan, dn=np.nan, lo=np.nan, hi=np.nan, med=np.nan, sd=np.nan)
    return dict(n=int(len(x)), up=float(np.quantile(x, 1 - alpha)), dn=float(np.quantile(x, alpha)), lo=float(np.quantile(x, alpha / 2)),
                hi=float(np.quantile(x, 1 - alpha / 2)), med=float(np.median(x)), sd=float(x.std(ddof=1)))


def seed_pair_diffs(base_cells, setting, det, win="init", seeds=None):
    """Differences x(seed a) - x(seed b) of fault-free runs of the SAME drive (all ordered pairs a != b, optionally restricted to `seeds`).
    This is the null distribution of the paired statistic (fault - same-world baseline): no fault, but different noise draws.  It is wider than the
    true same-world null (which is exactly 0 without a fault and shares the noise), so the resulting 5 % thresholds are conservative."""
    by = defaultdict(dict)
    for c in base_cells:
        if c["setting"] == setting and not c.get("failed") and c["label"] == "base" and (seeds is None or c["seed"] in seeds):
            x = stat(c, det, win)
            if np.isfinite(x):
                by[c["drive"]][c["seed"]] = x
    out = []
    for d, m in by.items():
        ks = sorted(m)
        out += [m[a] - m[b] for a in ks for b in ks if a != b]
    return np.array(out, float)


def calibrate_pairs(base_cells, setting, alpha=ALPHA_FA, win="init", seeds=None):
    """Thresholds of the paired statistic per detector, from seed-pair differences of fault-free runs (symmetric by construction)."""
    dets = DETECTORS + (("logrv",) if setting.startswith("rstar") else ())
    return {d: _thr_from(seed_pair_diffs(base_cells, setting, d, win, seeds), alpha) for d in dets}


def pair_false_alarm(base_cells, thr, setting, win="init", seeds=None):
    """Held-out check: rejection rate of the thresholds on seed-pair differences of other seeds.  dict det -> {mode: rate}."""
    out = {}
    for d, t in thr.items():
        x = seed_pair_diffs(base_cells, setting, d, win, seeds)
        out[d] = {m: (float(np.mean([reject(v, t, m) for v in x])) if len(x) else float("nan")) for m in MODES}
    return out


def paired_stat_deltas(cells, label, setting, det, win=None, base_label="base"):
    """dict drive -> list of x_fault - x_base over seeds (same drive, seed, setting; window of the fault class)."""
    base = {}; out = defaultdict(list)
    for c in cells:
        if c["label"] == base_label and c["setting"] == setting and not c.get("failed"):
            base[(c["drive"], c["seed"])] = c
    for c in cells:
        if c["label"] != label or c["setting"] != setting or c.get("failed"):
            continue
        b = base.get((c["drive"], c["seed"]))
        if b is None:
            continue
        w = win or eff_window(c["cls"])
        x, y = stat(c, det, w), stat(b, det, w)
        if np.isfinite(x) and np.isfinite(y):
            out[c["drive"]].append(x - y)
    return out


def paired_power(cells, thr, label, setting, det, mode, win=None):
    """Drive-clustered rejection rate of the PAIRED detector (fault - same-world baseline vs seed-pair thresholds).  Returns (rate, lo, hi, n_drives)."""
    by = defaultdict(list)
    for d, v in paired_stat_deltas(cells, label, setting, det, win).items():
        by[d] = [float(reject(x, thr[det], mode)) for x in v]
    if not by:
        return float("nan"), float("nan"), float("nan"), 0
    dm, _ = by_drive_mean(by); lo, hi = cluster_boot_ci(dm)
    return float(dm.mean()), lo, hi, len(dm)


# ----------------------------------------------------------------------------------------------- per-fork files
def load_forks(run_dir, cell):
    """(cols, array) of the per-fork records of a cell, from <run_dir>/forks/<drive>_s<seed>.npz."""
    from pathlib import Path
    z = np.load(Path(run_dir) / cell["fork_file"])
    return [str(c) for c in z["cols"]], z[cell["fork_key"]]


def unhealed_rate(cells, label, setting, deg=10.0):
    """Drive-clustered share of forks with |yaw error| > deg ('not self-healed').  Uses cell['unhealed_rate'] (threshold 10 deg as stored)."""
    by = defaultdict(list)
    for c in cells:
        if c["label"] == label and c["setting"] == setting and not c.get("failed") and np.isfinite(c.get("unhealed_rate", np.nan)):
            by[c["drive"]].append(c["unhealed_rate"])
    if not by:
        return float("nan"), float("nan"), float("nan")
    dm, _ = by_drive_mean(by); lo, hi = cluster_boot_ci(dm)
    return float(dm.mean()), lo, hi


def gap_profile(fault_arr, base_arr, cols, T=30, edges=(0, 5, 15, 30, 60, np.inf)):
    """Coverage change at T by time since the last IMU gap (paired by fork time with the same-world baseline).  Returns list of (lo, hi, n, d_cov)."""
    ix = {c: i for i, c in enumerate(cols)}
    bt = {round(float(r[ix["t"]]), 3): r[ix[f"cov{T}"]] for r in base_arr}
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        d = [r[ix[f"cov{T}"]] - bt[round(float(r[ix["t"]]), 3)] for r in fault_arr
             if np.isfinite(r[ix["dgap"]]) and lo <= r[ix["dgap"]] < hi and round(float(r[ix["t"]]), 3) in bt and np.isfinite(r[ix[f"cov{T}"]]) and np.isfinite(bt[round(float(r[ix["t"]]), 3)])]
        rows.append((lo, hi, len(d), float(np.mean(d)) if d else float("nan")))
    return rows


# ----------------------------------------------------------------------------------------------- formal-run additions (C2_DESIGN s12.4 F2 + review round-2 report items)
CATEGORY_RANK = {"absorbed": 0, "confound": 1, "visible": 2}      # registered direction: absorbed errors least detectable, visible most; confound in between (scoring of the ranking, an implementation choice)


def paired_power_by_drive(cells, thr, label, setting, det="nis", mode="two", win=None):
    """dict drive -> share of seeds whose PAIRED statistic (fault - same-world baseline) is rejected at the seed-pair thresholds."""
    return {d: float(np.mean([float(reject(x, thr[det], mode)) for x in v]))
            for d, v in paired_stat_deltas(cells, label, setting, det, win).items() if len(v)}


def fmt_power(x, digits=2):
    """Detection power as text.  Exactly 0 is written as undetectable at this threshold (review round 2), never as 'no effect'."""
    if x is None or not np.isfinite(x):
        return "n/a"
    return "0 (在此門檻下不可偵測)" if x == 0 else f"{x:.{digits}f}"


def _boot_drives(drives, fn, nboot=2000, seed=0, level=0.95):
    """Cluster bootstrap over drives: resample drives with replacement, recompute scalar fn(list_of_drives)."""
    rng = np.random.default_rng(seed); drives = list(drives)
    if len(drives) < 3:
        return float("nan"), float("nan")
    v = np.array([fn([drives[i] for i in rng.integers(0, len(drives), len(drives))]) for _ in range(nboot)], float)
    v = v[np.isfinite(v)]
    if not len(v):
        return float("nan"), float("nan")
    a = (1 - level) / 2
    return float(np.quantile(v, a)), float(np.quantile(v, 1 - a))


def f2_contrast(power, cat_of, classes, nboot=2000, seed=0):
    """F2 (C2_DESIGN s12.4): drive-level mean PAIRED two-sided NIS power of 'absorbed' classes minus that of 'visible' classes, among `classes`
    (the classes whose F1 hypotheses were rejected).  power: class -> {drive: power}.  For each drive the category value is the mean over the
    selected classes of the category.  Returns dict(diff, lo, hi, n_drives, absorbed=[...], visible=[...], mean_absorbed, mean_visible);
    diff is NaN (not estimable) when either category has no selected class."""
    ab = [c for c in classes if cat_of[c] == "absorbed" and c in power]; vi = [c for c in classes if cat_of[c] == "visible" and c in power]
    out = dict(absorbed=ab, visible=vi, diff=float("nan"), lo=float("nan"), hi=float("nan"), n_drives=0, mean_absorbed=float("nan"), mean_visible=float("nan"))
    if not ab or not vi:
        return out
    drives = sorted(set.intersection(*[set(power[c]) for c in ab + vi]))
    out["n_drives"] = len(drives)
    if not drives:
        return out
    def cat_val(ds, cs):
        return np.mean([np.mean([power[c][d] for c in cs]) for d in ds])
    out["mean_absorbed"] = float(cat_val(drives, ab)); out["mean_visible"] = float(cat_val(drives, vi))
    out["diff"] = out["mean_absorbed"] - out["mean_visible"]
    out["lo"], out["hi"] = _boot_drives(drives, lambda ds: cat_val(ds, ab) - cat_val(ds, vi), nboot, seed)
    return out


def _spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float("nan")
    from scipy.stats import spearmanr
    return float(spearmanr(x, y)[0])


def spearman_ranking(power, cat_of, classes, nboot=2000, seed=0):
    """Rank claim of s6 (cell level, drive-cluster bootstrap, no absolute values): Spearman rho between the registered category rank
    (absorbed 0 < confound 1 < visible 2) and the drive-mean PAIRED NIS power of each selected class.  Registered prediction: rho > 0.
    Returns dict(rho, lo, hi, n_classes)."""
    cs = [c for c in classes if c in power and cat_of[c] in CATEGORY_RANK]
    out = dict(rho=float("nan"), lo=float("nan"), hi=float("nan"), n_classes=len(cs))
    if len(cs) < 3:
        return out
    drives = sorted(set.intersection(*[set(power[c]) for c in cs]))
    if not drives:
        return out
    rk = [CATEGORY_RANK[cat_of[c]] for c in cs]
    f = lambda ds: _spearman(rk, [np.mean([power[c][d] for d in ds]) for c in cs])
    out["rho"] = f(drives); out["lo"], out["hi"] = _boot_drives(drives, f, nboot, seed)
    return out


def pair_false_alarm_merged(base_cells, thr, setting, win="init", seeds=None):
    """Held-out false-alarm check with the up and dn tails merged into one one-sided number (mean of the two) next to the two-sided rate.
    Seed-pair differences of a drive are strongly dependent (n runs give n(n-1) ordered pairs), so the EFFECTIVE sample size is about the number of
    runs, not the number of pairs.  Returns det -> dict(one=..., two=..., n_pairs=..., n_runs=...)."""
    fa = pair_false_alarm(base_cells, thr, setting, win, seeds)
    nruns = len([c for c in base_cells if c["setting"] == setting and c["label"] == "base" and not c.get("failed") and (seeds is None or c["seed"] in seeds)])
    return {d: dict(one=0.5 * (v["up"] + v["dn"]), two=v["two"], n_pairs=int(len(seed_pair_diffs(base_cells, setting, d, win, seeds))), n_runs=nruns) for d, v in fa.items()}


def init_failure_counts(cells):
    """label -> dict(n_failed, n_cells_world): number of worlds whose fault cell failed the frozen init gate (cells with failed=True), and worlds attempted."""
    worlds = defaultdict(set); failed = defaultdict(set)
    for c in cells:
        worlds[c["label"]].add((c["drive"], c["seed"]))
        if c.get("failed"):
            failed[c["label"]].add((c["drive"], c["seed"]))
    return {lb: dict(n_failed=len(failed[lb]), n_worlds=len(worlds[lb])) for lb in worlds}


def cov_eff_delta(cells, label, setting, T=30):
    """Like paired_delta but with cov_eff (forks inside the fault-effective window only; sensitivity)."""
    def g(c):
        d = c.get("cov_eff") or {}
        return d.get(str(T), d.get(T, np.nan))
    base = {(c["drive"], c["seed"]): g(c) for c in cells if c["label"] == "base" and c["setting"] == setting and not c.get("failed")}
    out = defaultdict(list)
    for c in cells:
        if c["label"] != label or c["setting"] != setting or c.get("failed"):
            continue
        k = (c["drive"], c["seed"]); v = g(c)
        if k in base and np.isfinite(v) and np.isfinite(base[k]):
            out[c["drive"]].append(v - base[k])
    return out
