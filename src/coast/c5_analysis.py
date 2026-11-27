"""C5 stage-1 analysis: every verdict is computed mechanically from the result files (no manual reading).  Pre-registration: research/phase3/stage5/C5_DESIGN.md (thresholds s3,
decision rules s4-s5).  Re-uses the frozen C2 statistics (c2_analysis: paired deltas, break test, Holm, seed-pair thresholds)."""
import json
from collections import Counter, defaultdict

import numpy as np

from . import c2_analysis as an
from .c2 import fault, eff_window
from .c5_b1 import plan_formal

# ----------------------------------------------------------------------------------------------- frozen thresholds (C5_DESIGN.md s3; the freeze manifest hashes this file)
TH = dict(
    harm=-0.10,                 # harmful: Delta_T <= harm (A's main setting)
    alpha=0.05,                 # Holm family-wise
    vis_ub=0.4,                 # invisible: one-sided 95% bootstrap UPPER bound of the paired two-sided NIS power < vis_ub   (power-ub == 0.4 -> H-D)
    g1_ref=0.870, g1_mult=1.5,  # G1: threshold half-width h <= 1.5 * 0.870 = 1.305 (per window; h == 1.305 passes)
    v1a_delta=-0.10, v1a_power=0.4,   # R x4:  Delta_30 <= -0.10 and power >= 0.4   (point estimates)
    v1b_power=0.8,              # R x1.5: power >= 0.8
    v1c_power=0.25,             # lever 8 m: power >= 0.25
    v2_delta=-0.10,             # Q x0.3: Delta_30 <= -0.10
    v3_init=(0.95, 1.00), v3_cov30=(0.70, 0.99), v3_nis=(0.3, 3.0), v3_fa=(0.02, 0.10),
    rep_n=7, rep_bias=4, rep_gap=3,           # replicate: n_HI >= 7, bias H-I >= 4 of 5, gap H-I >= 3 of 4, V1c passed
    notrep_n=5,                 # not replicated: n_N >= 5
    p1_harm=7, p1_hd=2, p4_g=3,  # partial: P4 = V1c failed or n_G >= 3; P1 = n_harm >= 7 and n_HD >= 2; else P2
    rho_a_max=0.15, rho_b1_min=0.25, rho_ratio_min=2.0,
    boot_n=2000, boot_seed=20261106,
)
T_END = (10, 30)
# the nine core points (A's stable H-I assignments in the bias-drift and IMU-gap families) and the four extra hypotheses of the Holm family (m = 13)
CORE = (("biasdrift", 3, 30), ("biasdrift", 6, 10), ("biasdrift", 6, 30), ("biasdrift", 16, 10), ("biasdrift", 16, 30),
        ("gap", 2.0, 10), ("gap", 2.0, 30), ("gap", 4.0, 10), ("gap", 4.0, 30))
EXTRA = (("delay", 0.5, 10), ("delay", 0.5, 30), ("qscale", 0.3, 10), ("qscale", 0.3, 30))
FAMILY = CORE + EXTRA
B1_LABELS = [f["label"] for f, _ in plan_formal()]                      # 14 cells: base + 13 levels (single source of truth: c5_b1.plan_formal)
A_LABELS = [f["label"] for f, fl in plan_formal() if "A" in fl]          # 5 cells: base, bias k=6/16, gap 2/4 s
STATES = ("H-I", "H-D", "U", "N", "G")
VERDICTS = ("INVALID", "REPLICATE", "NOT_REPLICATE", "PARTIAL_P1", "PARTIAL_P2", "PARTIAL_P4")


def pt(c, v, T):
    """(label, T) key of a point."""
    return (fault(c, v)["label"], T)


def _isbias(label):
    return label.startswith("biasdrift:")


def _isgap(label):
    return label.startswith("gap:")


# ----------------------------------------------------------------------------------------------- building blocks
def upper95(x, nboot=None, seed=None):
    """One-sided 95% UPPER bound of the mean of x (drive-level values): drive-cluster bootstrap, fixed seed, 95th percentile of the resampled means."""
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if not len(x):
        return float("nan")
    rng = np.random.default_rng(TH["boot_seed"] if seed is None else seed); n = TH["boot_n"] if nboot is None else nboot
    m = np.array([x[rng.integers(0, len(x), len(x))].mean() for _ in range(n)])
    return float(np.quantile(m, 0.95))


def classify_point(rejected, g1_ok, ub, delta, vis=None, harm=None):
    """State of one core point.  Holm-rejected: G if the information gate failed, else H-I (power upper bound < vis) or H-D.  Not rejected: U if the point estimate <= harm, else N."""
    vis = TH["vis_ub"] if vis is None else vis; harm = TH["harm"] if harm is None else harm
    if rejected:
        if not g1_ok:
            return "G"
        return "H-I" if ub < vis else "H-D"
    return "U" if delta <= harm else "N"


def decide(status, v):
    """status: dict core point (label, T) -> state; v: dict V1a V1b V1c V2 V3 REG -> bool.  Returns dict(verdict, counts, reasons).  Applied in order: INVALID, REPLICATE, NOT_REPLICATE, partial (P4 > P1 > P2)."""
    core = [pt(c, vv, T) for c, vv, T in CORE]
    st = {k: status[k] for k in core}
    n = Counter(st.values()); nHI, nHD, nU, nN, nG = (n[s] for s in ("H-I", "H-D", "U", "N", "G"))
    bias_hi = sum(1 for (lb, T), s in st.items() if _isbias(lb) and s == "H-I"); gap_hi = sum(1 for (lb, T), s in st.items() if _isgap(lb) and s == "H-I")
    counts = dict(n_HI=nHI, n_HD=nHD, n_U=nU, n_N=nN, n_G=nG, bias_HI=bias_hi, gap_HI=gap_hi, n_harm=nHI + nHD + nG)
    bad = [k for k in ("V1a", "V1b", "V2", "V3", "REG") if not v[k]]
    if bad:
        return dict(verdict="INVALID", counts=counts, reasons=bad)
    if nHI >= TH["rep_n"] and bias_hi >= TH["rep_bias"] and gap_hi >= TH["rep_gap"] and v["V1c"]:
        return dict(verdict="REPLICATE", counts=counts, reasons=[])
    if nN >= TH["notrep_n"]:
        return dict(verdict="NOT_REPLICATE", counts=counts, reasons=[])
    if (not v["V1c"]) or nG >= TH["p4_g"]:
        return dict(verdict="PARTIAL_P4", counts=counts, reasons=(["V1c"] if not v["V1c"] else []) + (["n_G>=3"] if nG >= TH["p4_g"] else []))
    if counts["n_harm"] >= TH["p1_harm"] and nHD >= TH["p1_hd"]:
        return dict(verdict="PARTIAL_P1", counts=counts, reasons=[])
    return dict(verdict="PARTIAL_P2", counts=counts, reasons=[])


def rho_conditions(rho_a, rho_b1):
    """The three mechanism conditions; NaN fails."""
    ok_a = bool(np.isfinite(rho_a) and rho_a <= TH["rho_a_max"]); ok_b = bool(np.isfinite(rho_b1) and rho_b1 >= TH["rho_b1_min"])
    ratio = rho_b1 / rho_a if (np.isfinite(rho_a) and np.isfinite(rho_b1) and rho_a > 0) else float("nan")
    ok_r = bool(np.isfinite(ratio) and ratio >= TH["rho_ratio_min"])
    return dict(rho_A=rho_a, rho_b1=rho_b1, ratio=ratio, ok_A=ok_a, ok_b1=ok_b, ok_ratio=ok_r, all=ok_a and ok_b and ok_r)


def stage2(verdict, rho_all):
    """Stage-2 (KF-GINS) rule, applied mechanically.  Returns (decision 'GO'|'NO-GO', reason)."""
    if verdict == "INVALID":
        return "NO-GO", "invalid stage 1: fix the program error, author decides about re-freezing; thresholds are not changed"
    if verdict == "PARTIAL_P1":
        return ("NO-GO", "b1 partial P1 (harm replicates, visibility changes) and the three rho conditions hold: configuration explains it") if rho_all else \
               ("GO", "b1 partial P1 but a rho condition fails: mechanism not pinned down, third-party filter needed")
    return "GO", {"REPLICATE": "b1 replicates: the position-update configuration is not the main cause", "NOT_REPLICATE": "harm side does not replicate: one self-written variant is too thin as evidence",
                  "PARTIAL_P2": "P2: power or sensitivity insufficient, structure independence not excluded", "PARTIAL_P4": "P4: detector sensitivity (V1c) or information gate failed, structure independence not excluded"}[verdict]


# ----------------------------------------------------------------------------------------------- data handling
def split_filters(cells):
    """(b1 cells, A cells); failed init records (filt 'all') belong to both (the preparation does not depend on the filter)."""
    b1 = [c for c in cells if c.get("filt") in ("b1", "all")]; a = [c for c in cells if c.get("filt") in ("A", "all")]
    return b1, a


def world_grid_problems(cells, drives_n, seeds, what):
    """Every (drive, seed) of the grid must have a baseline record (ok or failed)."""
    have = {(c["drive"], c["seed"]) for c in cells if c["label"] == "base"}
    ds = sorted({d for d, _ in have})
    prob = []
    if len(ds) != drives_n:
        prob.append(f"{what}: {len(ds)} drives found, {drives_n} expected")
    miss = [(d, s) for d in ds for s in seeds if (d, s) not in have]
    if miss:
        prob.append(f"{what}: {len(miss)} worlds missing, e.g. {miss[0]}")
    extra = sorted({s for _, s in have} - set(seeds))
    if extra:
        prob.append(f"{what}: unexpected seeds {extra}")
    return prob


def cell_completeness(cells, worlds, labels, what):
    """Every analysis-set world must have each expected label (a non-failed cell, or a failed-init record of that label)."""
    have = defaultdict(set)
    for c in cells:
        if (c["drive"], c["seed"]) in worlds:
            have[(c["drive"], c["seed"])].add(c["label"])
    miss = [(w, lb) for w in sorted(worlds) for lb in labels if lb not in have[w]]
    return [f"{what}: {len(miss)} (world, cell) pairs missing, e.g. {miss[0]}"] if miss else []


def drive_means(dd):
    return an.by_drive_mean(dd)[0] if dd else np.array([])


def break_row(dm, drop):
    dm = np.asarray(dm, float); dm = dm[np.isfinite(dm)]
    if len(dm) < 3:
        return dict(mean=float(dm.mean()) if len(dm) else float("nan"), se=float("nan"), t=float("nan"), p=1.0, n=len(dm))
    m, se, t, p = an.break_test(dm, drop)
    return dict(mean=m, se=se, t=t, p=1.0 if not np.isfinite(p) else p, n=len(dm))


def thresholds(pool):
    """Seed-pair thresholds of the fault-free b1 runs (all 12 seeds) per window; h = two-sided half-width of the NIS threshold."""
    thr = {w: an.calibrate_pairs(pool, "cal", win=w) for w in ("init", "bias")}
    return thr, {w: thr[w]["nis"]["hi"] for w in thr}


def raw_points(P, thr, labels_T):
    """Per (label, T): drive-mean deltas, paired two-sided NIS power (drive-level values), its upper bound."""
    raw = {}
    for lb, T in labels_T:
        cls = lb.split(":")[0]; win = eff_window(cls)
        dm = drive_means(an.paired_delta(P, lb, "cal", T))
        pw = np.array(list(an.paired_power_by_drive(P, thr[win], lb, "cal", "nis", "two", win).values()), float)
        raw[(lb, T)] = dict(dm=dm, win=win, power=float(pw.mean()) if len(pw) else float("nan"), ub=upper95(pw), n_power=len(pw))
    return raw


def family_states(raw, h, drop=-TH["harm"], vis=None, g1_cap=None):
    """Holm over the 13 family hypotheses and the state of every family point.  Returns dict (label, T) -> dict(state, mean, se, p, p_holm, reject, power, ub, h, g1_ok)."""
    cap = TH["g1_mult"] * TH["g1_ref"] if g1_cap is None else g1_cap
    keys = [pt(c, v, T) for c, v, T in FAMILY]
    rows = {k: break_row(raw[k]["dm"], drop) for k in keys}
    adj, rej = an.holm([rows[k]["p"] for k in keys], TH["alpha"])
    out = {}
    for k, a, r in zip(keys, adj, rej):
        g1 = bool(h[raw[k]["win"]] <= cap)
        out[k] = dict(state=classify_point(bool(r), g1, raw[k]["ub"], rows[k]["mean"], vis=vis, harm=-drop), mean=rows[k]["mean"], se=rows[k]["se"], p=rows[k]["p"], p_holm=float(a),
                      reject=bool(r), power=raw[k]["power"], ub=raw[k]["ub"], h=float(h[raw[k]["win"]]), g1_ok=g1, n_drives=rows[k]["n"])
    return out


def rho_per_filter(cells, filt, worlds):
    """rho of the filter on the baseline cells: per-run post-burn-in median -> drive median over seeds -> median over drives."""
    by = defaultdict(list)
    for c in cells:
        if c.get("filt") == filt and c["label"] == "base" and c["setting"] == "cal" and not c.get("failed") and (c["drive"], c["seed"]) in worlds and np.isfinite(c.get("rho_med", np.nan)):
            by[c["drive"]].append(c["rho_med"])
    return float(np.median([np.median(v) for v in by.values()])) if by else float("nan")


def rho_by_label(cells, filt, worlds):
    by = defaultdict(lambda: defaultdict(list))
    for c in cells:
        if c.get("filt") == filt and not c.get("failed") and (c["drive"], c["seed"]) in worlds and np.isfinite(c.get("rho_med", np.nan)):
            by[c["label"]][c["drive"]].append(c["rho_med"])
    return {lb: float(np.median([np.median(v) for v in d.values()])) for lb, d in by.items()}


def pooled_cov(cells, T):
    by = defaultdict(list)
    for c in cells:
        v = c["cov"].get(str(T), c["cov"].get(T, float("nan")))
        if np.isfinite(v):
            by[c["drive"]].append(v)
    return float(np.mean([np.mean(v) for v in by.values()])) if by else float("nan")


def v3_checks(pool, c2_cells):
    """V3 on the fault-free b1 runs of all 12 seeds: (1) init accepted identical to C2 for every world and pass rate in range; (2) coverage T=30, mean NIS, split-half false alarm in range
    (split-half as scripts/c2_analyze.py:92-101: calibrate on every other seed, rate on the other half; one-sided = up/dn merged, and two-sided; both must be in range)."""
    base = [c for c in pool if c["label"] == "base" and c["setting"] == "cal" and not c.get("failed")]
    ref = {(c["drive"], c["seed"]): c["init"]["accepted"] for c in c2_cells if c["label"] == "base" and c["setting"] == "cal" and not c.get("failed")}
    mism = [(c["drive"], c["seed"]) for c in base if ref.get((c["drive"], c["seed"])) != c["init"]["accepted"]]
    rate = float(np.mean([c["init"]["accepted"] for c in base])) if base else float("nan")
    cov30 = pooled_cov(base, 30); nis = float(np.nanmean([c["stats"]["nis_mean"] for c in base])) if base else float("nan")
    seeds = sorted({c["seed"] for c in base}); fa1 = fa2 = float("nan")
    if len(seeds) >= 6:
        h1, h2 = set(seeds[::2]), set(seeds[1::2])
        t1 = an.calibrate_pairs(pool, "cal", win="init", seeds=h1)
        if t1["nis"]["n"] >= 60:
            fa = an.pair_false_alarm_merged(pool, t1, "cal", win="init", seeds=h2)["nis"]; fa1, fa2 = fa["one"], fa["two"]
    inr = lambda x, r: bool(np.isfinite(x) and r[0] <= x <= r[1])
    parts = dict(init_identical=(not mism and len(base) > 0), init_rate=inr(rate, TH["v3_init"]), cov30=inr(cov30, TH["v3_cov30"]), nis=inr(nis, TH["v3_nis"]),
                 fa_one=inr(fa1, TH["v3_fa"]), fa_two=inr(fa2, TH["v3_fa"]))
    return dict(passed=all(parts.values()), parts=parts, values=dict(init_rate=rate, n_init_mismatch=len(mism), cov30=cov30, nis=nis, fa_one=fa1, fa_two=fa2, n_runs=len(base)))


def reg_check(reg):
    """P1 regression (called REG here): the regression JSON(s) must contain the same-process bitwise check and the stored-C2 check, all passed."""
    if not reg:
        return dict(passed=False, why="regression result missing")
    need = {"same_process_bitwise", "stored_c2_within_tol", "offset_matches_stored"}
    got = {}
    for r in reg:
        for ch in r.get("checks", []):
            got.setdefault(ch["name"], []).append(bool(ch["pass"]))
    miss = sorted(need - set(got))
    if miss:
        return dict(passed=False, why=f"checks missing: {miss}")
    bad = sorted(k for k, v in got.items() if not all(v))
    return dict(passed=not bad, why=("failed: " + ", ".join(bad)) if bad else "")


# ----------------------------------------------------------------------------------------------- the whole analysis
def analyze(formal, baseline, c2_cells, regress, *, expect=None):
    """formal / baseline: lists of cells (results_formal / results_base of C5); c2_cells: the frozen C2 results (A's baseline + all cells); regress: list of regression JSON dicts.
    expect: dict(drives=17, formal_seeds=..., base_seeds=...) for the completeness gate.  Returns a plain dict (JSON-serialisable except numpy scalars)."""
    expect = expect or dict(drives=17, formal_seeds=tuple(range(1000, 1006)), base_seeds=tuple(range(1006, 1012)))
    b1_f, a_f = split_filters(formal); b1_b, _ = split_filters(baseline)
    prob = world_grid_problems([c for c in b1_f if c["label"] == "base"], expect["drives"], expect["formal_seeds"], "formal b1") \
        + world_grid_problems([c for c in b1_b if c["label"] == "base"], expect["drives"], expect["base_seeds"], "baseline-only b1")
    wF, wB = an.accepted_worlds(b1_f), an.accepted_worlds(b1_b)
    P = an.restrict(b1_f, wF); B = an.restrict(b1_b, wB)
    prob += cell_completeness(P, wF, B1_LABELS, "b1 cells") + cell_completeness(an.restrict(a_f, wF), wF, A_LABELS, "A cells")
    res = dict(problems=prob, n_worlds_formal=len(wF), n_worlds_base=len(wB))
    if prob:
        res.update(verdict="INCOMPLETE", stage2=("NO-GO", "not decidable, result files incomplete: " + "; ".join(prob)))
        return res
    pool = B + [c for c in P if c["label"] == "base" and not c.get("failed")]
    thr, h = thresholds(pool)
    keys = [pt(c, v, T) for c, v, T in FAMILY]
    vk = [pt("rscale", 4.0, 30), pt("rscale", 1.5, 30), pt("lever", 8.0, 30), pt("qscale", 0.3, 30)]
    raw = raw_points(P, thr, keys + vk)
    fam = family_states(raw, h)
    status = {k: v["state"] for k, v in fam.items()}
    pw = lambda lb: raw[(lb, 30)]["power"]; dl = lambda lb: break_row(raw[(lb, 30)]["dm"], -TH["harm"])["mean"]
    v3 = v3_checks(pool, c2_cells); rg = reg_check(regress)
    ge = lambda x, y: bool(np.isfinite(x) and x >= y); le = lambda x, y: bool(np.isfinite(x) and x <= y)
    v = dict(V1a=le(dl("rscale:4"), TH["v1a_delta"]) and ge(pw("rscale:4"), TH["v1a_power"]), V1b=ge(pw("rscale:1.5"), TH["v1b_power"]), V1c=ge(pw("lever:8"), TH["v1c_power"]),
             V2=le(dl("qscale:0.3"), TH["v2_delta"]), V3=v3["passed"], REG=rg["passed"])
    verdict = decide(status, v)
    rho = rho_conditions(rho_per_filter(a_f, "A", wF), rho_per_filter(P, "b1", wF))
    s2 = stage2(verdict["verdict"], rho["all"])
    # descriptive (not part of the decision): sensitivity of n_HI to the cut-offs, per-cell tables, cross-filter comparison
    sens = {}
    for drop in (0.05, 0.10, 0.15):
        for vis in (0.2, 0.4, 0.6):
            f2 = family_states(raw, h, drop=drop, vis=vis); sens[(drop, vis)] = Counter(f2[pt(c, vv, T)]["state"] for c, vv, T in CORE)
    res.update(verdict=verdict["verdict"], counts=verdict["counts"], reasons=verdict["reasons"], v=v, v3=v3, reg=rg, h=h, rho=rho, family=fam, stage2=s2, status=status,
               v_values=dict(rscale4_delta30=dl("rscale:4"), rscale4_power=pw("rscale:4"), rscale15_power=pw("rscale:1.5"), lever8_power=pw("lever:8"), qscale03_delta30=dl("qscale:0.3")),
               sensitivity={f"harm{d:g}_vis{vv:g}": dict(c) for (d, vv), c in sens.items()}, thr_nis={w: dict(n=thr[w]["nis"]["n"], sd=thr[w]["nis"]["sd"], hi=thr[w]["nis"]["hi"]) for w in thr})
    res["descriptive"] = descriptive(P, a_f, c2_cells, thr, wF)
    return res


def descriptive(P, a_cells, c2_cells, thr, worlds):
    """Per-cell table of b1 (Delta10, Delta30 with drive bootstrap CI, paired NIS power, rho), cross-filter differences against A's frozen C2 deltas, Spearman of the Delta30 ordering."""
    out = dict(cells=[], cross=[], spearman=float("nan"))
    labels = [lb for lb in B1_LABELS if lb != "base"]
    rho = rho_by_label(P, "b1", worlds)
    c2w = an.restrict(c2_cells, an.accepted_worlds(c2_cells))
    d30 = {}
    for lb in labels:
        win = eff_window(lb.split(":")[0]); row = dict(label=lb)
        for T in (10, 30):
            dm = drive_means(an.paired_delta(P, lb, "cal", T)); row[f"d{T}"] = float(np.nanmean(dm)) if len(dm) else float("nan")
            row[f"d{T}_ci"] = an.cluster_boot_ci(dm) if len(dm) > 2 else (float("nan"), float("nan"))
        pw = an.paired_power_by_drive(P, thr[win], lb, "cal", "nis", "two", win); row["power"] = float(np.mean(list(pw.values()))) if pw else float("nan")
        row["rho"] = rho.get(lb, float("nan")); out["cells"].append(row)
        dA = an.paired_delta(c2w, lb, "cal", 30); dB = an.paired_delta(P, lb, "cal", 30)
        common = sorted(set(dA) & set(dB))
        if len(common) > 2:
            ma = np.array([np.nanmean(dA[d]) for d in common]); mb = np.array([np.nanmean(dB[d]) for d in common]); diff = mb - ma
            out["cross"].append(dict(label=lb, d30_A=float(ma.mean()), d30_b1=float(mb.mean()), diff=float(diff.mean()), diff_ci=an.cluster_boot_ci(diff)))
            d30[lb] = (float(ma.mean()), float(mb.mean()))
    if len(d30) >= 3:
        out["spearman"] = an._spearman([v[0] for v in d30.values()], [v[1] for v in d30.values()])
    out["specificity"] = {lb: next((r["d30"] for r in out["cells"] if r["label"] == lb), float("nan")) for lb in ("biasdrift:1", "gap:0.5")}
    out["rho_A_by_label"] = rho_by_label(a_cells, "A", worlds)
    return out


# ----------------------------------------------------------------------------------------------- report
def _f(x, d=3):
    return "nan" if x is None or not np.isfinite(x) else f"{x:+.{d}f}"


def render(res):
    L = ["# C5 stage 1 result (auto-generated by scripts/c5_analyze.py; every verdict is mechanical)", ""]
    if res["problems"]:
        L += ["## INCOMPLETE -- no verdict", ""] + [f"- {p}" for p in res["problems"]] + ["", f"stage 2: {res['stage2'][0]} ({res['stage2'][1]})"]
        return "\n".join(L) + "\n"
    c = res["counts"]
    L += [f"worlds in analysis set (A3): formal {res['n_worlds_formal']}, baseline-only {res['n_worlds_base']}", "",
          f"## Verdict: **{res['verdict']}**" + (f"  (reasons: {', '.join(res['reasons'])})" if res["reasons"] else ""), "",
          f"counts over the 9 core points: H-I {c['n_HI']}, H-D {c['n_HD']}, U {c['n_U']}, N {c['n_N']}, G {c['n_G']}; bias H-I {c['bias_HI']}/5, gap H-I {c['gap_HI']}/4, n_harm {c['n_harm']}", "",
          f"## Stage 2: **{res['stage2'][0]}** -- {res['stage2'][1]}", "",
          "## Validity checks", "", "| check | passed | value |", "|---|---|---|"]
    vv = res["v_values"]
    L += [f"| V1a R x4: d30 <= -0.10 and power >= 0.4 | {res['v']['V1a']} | d30 {_f(vv['rscale4_delta30'])}, power {vv['rscale4_power']:.2f} |",
          f"| V1b R x1.5: power >= 0.8 | {res['v']['V1b']} | power {vv['rscale15_power']:.2f} |",
          f"| V1c lever 8 m: power >= 0.25 | {res['v']['V1c']} | power {vv['lever8_power']:.2f} |",
          f"| V2 Q x0.3: d30 <= -0.10 | {res['v']['V2']} | d30 {_f(vv['qscale03_delta30'])} |",
          f"| V3 baseline sanity | {res['v']['V3']} | {json.dumps({k: (round(x, 4) if isinstance(x, float) else x) for k, x in res['v3']['values'].items()})}; parts {res['v3']['parts']} |",
          f"| REG regression | {res['v']['REG']} | {res['reg']['why'] or 'ok'} |", "",
          f"G1: threshold half-width h (NIS, 12 fault-free seeds): init {res['h']['init']:.3f}, bias {res['h']['bias']:.3f}; cap 1.305; A: 0.870.", "",
          "## Core points and Holm family (m = 13)", "", "| point | T | d (drive mean) | se | p | Holm p | reject | power | power UB95 | h | G1 | state |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for (lb, T), r in res["family"].items():
        L.append(f"| {lb} | {T} | {_f(r['mean'])} | {r['se']:.3f} | {r['p']:.4f} | {r['p_holm']:.4f} | {r['reject']} | {r['power']:.2f} | {r['ub']:.2f} | {r['h']:.3f} | {r['g1_ok']} | {r['state']} |")
    r = res["rho"]
    L += ["", "## Mechanism: rho = tr(H P H')_EN / tr(R_p)_EN, baseline cell, post burn-in executed position updates (run median -> drive median -> median over drives)", "",
          f"rho_A = {r['rho_A']:.3f} (<= 0.15: {r['ok_A']}), rho_b1 = {r['rho_b1']:.3f} (>= 0.25: {r['ok_b1']}), ratio = {r['ratio']:.2f} (>= 2: {r['ok_ratio']}); all three: {r['all']}", "",
          "## Descriptive (not part of any verdict, uncorrected)", "", "n_HI under 9 cut-off settings (harm cut x visibility cut, pooled thresholds only; the 18-setting version of paper A's Table G also has within-donor thresholds, not reproduced here):", ""]
    for k, d in res["sensitivity"].items():
        L.append(f"- {k}: " + ", ".join(f"{s} {d.get(s, 0)}" for s in STATES))
    ds = res["descriptive"]
    L += ["", "| cell | d10 [95% CI] | d30 [95% CI] | paired NIS power | rho |", "|---|---|---|---|---|"]
    for x in ds["cells"]:
        L.append(f"| {x['label']} | {_f(x['d10'])} [{x['d10_ci'][0]:+.2f},{x['d10_ci'][1]:+.2f}] | {_f(x['d30'])} [{x['d30_ci'][0]:+.2f},{x['d30_ci'][1]:+.2f}] | {x['power']:.2f} | {x['rho']:.3f} |")
    L += ["", "Cross-filter paired difference of d30 (b1 minus A's frozen C2 result, per drive, 95% drive bootstrap CI):", "", "| cell | A d30 | b1 d30 | b1 - A [CI] |", "|---|---|---|---|"]
    for x in ds["cross"]:
        L.append(f"| {x['label']} | {_f(x['d30_A'])} | {_f(x['d30_b1'])} | {_f(x['diff'])} [{x['diff_ci'][0]:+.2f},{x['diff_ci'][1]:+.2f}] |")
    L += ["", f"Spearman correlation of the d30 ordering, A vs b1 (cells in both): {ds['spearman']:.2f}", "",
          "Specificity controls (d30 <= -0.10 would be noted as 'more fragile than A'): " + ", ".join(f"{k} {_f(v)}" for k, v in ds["specificity"].items()), "",
          "Not automated: delay 0.5 s time-alignment note (A applies positions up to 20 ms late); reported as a fixed text in the manuscript."]
    return "\n".join(L) + "\n"
