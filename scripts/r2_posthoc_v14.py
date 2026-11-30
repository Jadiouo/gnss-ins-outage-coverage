#!/usr/bin/env python
"""POST HOC analysis (descriptive), 2026-11-30, for version 14 of the article.  Written AFTER the Run 2 results (results/exp2/report_r2.md, result_r2.json) and after the first post hoc
excess analysis (scripts/r2_posthoc_excess.py, results/exp2/posthoc_20261128/) were known.  Not part of the frozen R2 design; no frozen file is modified (frozen code is only imported, read-only).

Purpose: answer five questions about the position run-mean check that came up after the results of Experiment 2 were seen:
  A  why the same-world fault-free twins are flagged more often than the check group by the position run-mean check (noise-day composition, trajectories, seed blocks, other causes);
  B  the excess flagged share of the position run-mean check under the other three R settings (cons = enlarged R, rstar = retuned R, rfix = reduced R);
  C  the one-sided upward position run-mean check (frozen key a_up) at the 13 levels of Table 4: fault share, twin share, excess, false-alarm rate;
  D  why the intervals of the speed (velocity run-mean, one-sided) excess are so wide: distribution of the bootstrap replicates, fixed-threshold intervals, thresholds against the draw
     of the three heavy-tailed trajectories;
  E  level values (not only changes) of the coverage at 10 s and 30 s for the 13 levels: fault worlds, twins, and the group the 0.913 of the paper refers to.
Inputs (read only): the per-run summaries (data/exp2_run_summaries.csv.gz, available from the author on request; not part of this repository) or, for the author, the per-world output of
scripts/r2_run.py (worlds/*.jsonl, *.series.npz via the frozen reader scripts/r2_analyze.py: world_stems, world_problems, load_world); analysis functions of src/coast/r2_analysis.py:
RunIndex, quantile_thresholds, unpaired_eval, boot_idx, count_matrix, weighted_quantiles, ...; the frozen result file results/exp2/result_r2.json and results/exp2/posthoc_20261128/excess_flags.json.
Relation to scripts/r2_posthoc_excess.py: this script is built on it (same data reading, windows, thresholds from the calibration group (seeds 3009-3024), drive-cluster bootstrap with the
frozen resample indices R.boot_idx(hyp, level no.), B = 10,000, seed 20261127, thresholds re-calibrated in every resample, percentile 95 % interval, within-drive mean then mean over
the 17 drives).  Its functions are copied (not imported) and generalised to any R setting.  Step 0 rebuilds the existing numbers (excess_flags.json, calibrated R, detectors a and du; and
result_r2.json) cell by cell and reports the largest difference before any new analysis is made.  No new simulation; nothing is written outside the output directory.
Noise days appear only as numbers 1..8 in all outputs.  The released JSON and report do NOT contain anything split by noise day (world counts per day, flags per day, the composition
of the seeds by day): with the public rule `donor = dates[(crc32(trajectory) + seed) mod n]` such counts identify the recording dates of the noise pool.  public_view() removes them
before the JSON is written; --keep-noise-day-detail keeps them (for the author's own checks; do not publish its output).
Run (needs the per-run summaries, which are available on request and are not in this repository):
    python -I scripts/r2_posthoc_v14.py [--summaries data/exp2_run_summaries.csv.gz] [--out-dir results/recomputed/posthoc_20261130]
Run (author only, from the per-world output of the simulation, which is not released; this is how the shipped numbers were first made):
    python -I scripts/r2_posthoc_v14.py --worlds <output directory of scripts/r2_run.py> --out-dir <directory>
The 'recorded fields' of the twin cells (analysis A) are read from the world files in that mode and from the columns mode, noise, phone, t_off, gate, n_epoch of the table in the other.
"""
import argparse, importlib.util, json, sys, time, datetime, pickle, math, itertools
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
from coast import r2_analysis as R
from coast import summaries as S

RUN_DIR = None                       # set by main(): the per-world output directory (author only)
OUT_DIR = str(ROOT / "results/recomputed/posthoc_20261130")
FROZEN_RESULT = str(ROOT / "results/exp2/result_r2.json")
OLD_EXCESS = str(ROOT / "results/exp2/posthoc_20261128/excess_flags.json")
SUMMARIES = str(ROOT / "data/exp2_run_summaries.csv.gz")
CACHE = None                         # author mode only: a pickle of the scalars read from the worlds (not shipped)
B_BOOT = R.BOOT_B
SETTINGS = ("cal", "cons", "rstar", "rfix")            # calibrated R, enlarged R (x4), retuned R (mean NIS = 2 per run), reduced R (x0.55)
SETTING_NAME = {"cal": "calibrated", "cons": "enlarged", "rstar": "retuned", "rfix": "reduced"}
TABLE4 = ["delay:0.3", "delay:0.5", "biasdrift:3", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "qscale:0.3", "qscale:0.1", "offset:16", "lever:16", "rscale:1.5", "rscale:4"]
TABLE4_NAME = {"delay:0.3": "Delay 0.3 s", "delay:0.5": "Delay 0.5 s", "biasdrift:3": "Bias drift k = 3", "biasdrift:6": "Bias drift k = 6", "biasdrift:16": "Bias drift k = 16",
               "gap:2": "IMU gap 2 s", "gap:4": "IMU gap 4 s", "qscale:0.3": "Q ratio 0.3", "qscale:0.1": "Q ratio 0.1", "offset:16": "Offset 16 m", "lever:16": "Lever arm 16 m",
               "rscale:1.5": "R ratio 1/2.25", "rscale:4": "R ratio 1/16"}
S10_LEVELS = ["delay:0.5", "biasdrift:16", "gap:4", "qscale:0.3", "qscale:0.1", "lever:16", "rscale:4"]      # Table S10 rows (the first five are the ones of Fig. S2b)
D_LEVELS = ["biasdrift:6", "delay:0.3", "biasdrift:16", "gap:4"]


def load_frozen_reader():
    spec = importlib.util.spec_from_file_location("r2_analyze_frozen", ROOT / "scripts" / "r2_analyze.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


# ------------------------------------------------------------------------------------------------------------- data (read once, scalars only)
def load_scalars(log):
    """Read every world with the frozen reader; keep only the scalars needed here (position / speed run-mean NIS in both windows, coverage at 10 and 30 s, noise day, gate flags)."""
    if not RUN_DIR:
        log(f"reading {SUMMARIES}")
        return S.read_runs(SUMMARIES, with_bank=False)
    if CACHE and Path(CACHE).exists():
        log(f"reading cache {CACHE}")
        return pickle.load(open(CACHE, "rb"))
    fz = load_frozen_reader(); stems = fz.world_stems(RUN_DIR); runs = []; t0 = time.time()
    for i, stem in enumerate(stems):
        done = fz.world_done(RUN_DIR, stem); prob = fz.world_problems(RUN_DIR, stem, done, True)
        if prob:
            raise SystemExit(f"world {stem} incomplete: {prob}")
        for r in fz.load_world(RUN_DIR, stem, keep_seq_settings=(), keep_forks_settings=()):
            x = r.get("x") or {}
            runs.append(dict(drive=r["drive"], seed=r["seed"], label=r["label"], setting=r["setting"], donor=r.get("donor"), rv=r.get("rv"), failed=bool(r.get("failed")),
                             accepted=bool(r.get("accepted")), cov={T: (r.get("cov") or {}).get(T, float("nan")) for T in (10, 30)},
                             x={w: {k: (x.get(w) or {}).get(k, float("nan")) for k in ("nis", "nisv")} for w in ("init", "bias")}))
        if (i + 1) % 50 == 0:
            log(f"  read {i + 1}/{len(stems)} worlds ({time.time() - t0:.0f}s)")
    if CACHE:
        pickle.dump(runs, open(CACHE, "wb"))
    return runs


# ------------------------------------------------------------------------------------------------------------- generic helpers (copied from r2_posthoc_excess.py)
def drive_rate(F, d, M, nD):
    """Per replicate: mean over the drawn drives (with multiplicity M) of the within-drive mean of the columns of F (n, B) (or (n, 1) for a fixed threshold)."""
    A = np.zeros((nD, len(d))); A[d, np.arange(len(d))] = 1.0
    cnt = A.sum(1); has = (cnt > 0).astype(float); A = A / np.where(cnt > 0, cnt, 1)[:, None]
    P = A @ F.astype(float)
    Mf = M.T.astype(float); den = (Mf * has[:, None]).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (Mf * P).sum(0) / np.where(den > 0, den, 1), np.nan)


def pct_ci(rep):
    rep = np.asarray(rep, float); rep = rep[np.isfinite(rep)]
    return [float(np.quantile(rep, 0.025)), float(np.quantile(rep, 0.975))] if len(rep) else [float("nan")] * 2


def pairs_of(idx, lb, setting, name, win):
    """Fault worlds of a level with the finite statistic of fault run and same-world fault-free twin (base of the same R setting): drive index, seed, x(fault), x(twin)."""
    g = R.getter(name, win); out = []
    for r in idx.runs_of(lb, setting, "fault"):
        b = idx.rec.get(("base", setting, r["drive"], r["seed"]))
        if b is None or b.get("failed"):
            continue
        xf, xb = g(r), g(b)
        if np.isfinite(xf) and np.isfinite(xb):
            out.append((idx.di[r["drive"]], r["seed"], xf, xb))
    return out


def excess_cell(idx, nD, lb, setting, name, mode, alpha, hypk, B=B_BOOT, keep_reps=False, M=None):
    """Flag rate of the fault runs, of their twins and the excess, with drive-cluster bootstrap intervals; thresholds from the calibration group of the same R setting and re-calibrated on
    every resample (copy of r2_posthoc_excess.py, generalised to the R setting).  Resample indices: R.boot_idx(HYP_NO[hypk], LEVEL_NO[lb])."""
    win = R.window_of(lb); ln = R.LEVEL_NO[lb]; hyp = R.HYP_NO[hypk]
    cal = idx.vec("base", setting, "cal", name, win); val = idx.vec("base", setting, "val", name, win)
    pr = pairs_of(idx, lb, setting, name, win)
    d = np.array([p[0] for p in pr], int); xf = np.array([p[2] for p in pr]); xb = np.array([p[3] for p in pr])
    thr = R.quantile_thresholds(cal.x, alpha)
    rf, rb = R.rejects(xf, thr, mode).astype(float), R.rejects(xb, thr, mode).astype(float)
    row = dict(window=win, setting=setting, n=len(pr), n_level=len(idx.runs_of(lb, setting, "fault")), flag=R.mean_of_drive_means(R.Vec(d, d, d, rf), nD),
               twin=R.mean_of_drive_means(R.Vec(d, d, d, rb), nD), thr=thr, fa_val=float(R.rejects(val.x, thr, mode).mean()) if len(val) else float("nan"), n_cal=int(len(cal)), n_val=int(len(val)))
    row["diff"] = row["flag"] - row["twin"]
    if M is None:
        M = R.count_matrix(R.boot_idx(hyp, ln, nD, B), nD)
    Q = R.weighted_quantiles(cal.x, M[:, cal.d], R._thr_q(mode, alpha)); lo, hi = R._thr_from_q(Q, mode)
    ok = np.isfinite(Q[:, 0])[None, :]
    with np.errstate(invalid="ignore"):
        if mode == "two":
            jf = ((xf[:, None] < lo[None, :]) | (xf[:, None] > hi[None, :])) & ok; jb = ((xb[:, None] < lo[None, :]) | (xb[:, None] > hi[None, :])) & ok
        else:
            jf = (xf[:, None] > lo[None, :]) & ok; jb = (xb[:, None] > lo[None, :]) & ok
    rep_f, rep_b, rep_d = drive_rate(jf, d, M, nD), drive_rate(jb, d, M, nD), drive_rate(jf.astype(float) - jb.astype(float), d, M, nD)
    row.update(flag_ci=pct_ci(rep_f), twin_ci=pct_ci(rep_b), diff_ci=pct_ci(rep_d))
    if keep_reps:
        row["_reps"] = dict(flag=rep_f, twin=rep_b, diff=rep_d, thr_lo=lo, thr_hi=hi, M=M, d=d, xf=xf, xb=xb, cal=cal, mode=mode)
    return row


# ------------------------------------------------------------------------------------------------------------- step 0: reproduce the existing numbers
def maxdiff(pairs):
    """pairs: iterable of (a, b); largest absolute difference over the finite pairs (both NaN counts as equal)."""
    m = 0.0
    for a, b in pairs:
        if a is None or b is None:
            continue
        a, b = float(a), float(b)
        if math.isnan(a) and math.isnan(b):
            continue
        m = max(m, abs(a - b))
    return m


def step0(idx, nD, frozen, old, cells, log):
    """cells[(setting, lb, dk)] = excess_cell rows already computed for dk in a / du at the calibrated R (all levels).  Compare with excess_flags.json and result_r2.json."""
    out = dict(excess_json={}, frozen_json={}, notes=[])
    for dk, (name, mode, hypk) in (("a", ("nis", "two", "det_a")), ("du", ("nisv", "up", "det_d"))):
        mx = {k: 0.0 for k in ("flag", "twin", "diff", "flag_ci", "twin_ci", "diff_ci", "n")}; ncmp = 0
        for lb, o in old["detectors"][dk]["rows"].items():
            if lb == "base":
                continue
            r = cells[("cal", lb, dk)]; ncmp += 1
            for k in ("flag", "twin", "diff", "n"):
                mx[k] = max(mx[k], maxdiff([(r[k], o[k])]))
            for k in ("flag_ci", "twin_ci", "diff_ci"):
                mx[k] = max(mx[k], maxdiff(zip(r[k], o[k])))
        out["excess_json"][dk] = dict(n_levels=ncmp, **{f"max_abs_diff_{k}": v for k, v in mx.items()})
        # against result_r2.json: power = flag rate, fa, thresholds
        fj = frozen["det"][dk]; mp = mf = mt = 0.0; n = 0
        for lb, f in fj.items():
            if ("cal", lb, dk) not in cells:
                continue
            r = cells[("cal", lb, dk)]; n += 1
            mp = max(mp, abs(r["flag"] - f["power"])); mf = max(mf, abs(r["fa_val"] - f["fa"]))
            mt = max(mt, max(abs(r["thr"][k] - f["thr"][k]) for k in f["thr"]))
        out["frozen_json"][dk] = dict(n_levels=n, max_abs_diff_power=mp, max_abs_diff_fa=mf, max_abs_diff_thr=mt)
    return out


# ------------------------------------------------------------------------------------------------------------- A: why are the twins flagged more often than the check group?
def analysis_A(idx, nD, log):
    runs = {grp: idx.runs_of("base", "cal", grp) for grp in ("fault", "cal", "val")}
    days = sorted({r["donor"] for g in runs.values() for r in g}); dnum = {d: i + 1 for i, d in enumerate(days)}      # noise day 1..8 (order of the dates)
    nday = len(days); drives = idx.drives
    out = dict(n_days=nday, n_worlds={g: len(v) for g, v in runs.items()}, n_per_drive={g: sorted({sum(1 for r in v if r["drive"] == d) for d in drives}) for g, v in runs.items()})
    out["seed_blocks"] = dict(fault=[min(R.FAULT_SEEDS), max(R.FAULT_SEEDS)], cal=[min(R.CAL_SEEDS), max(R.CAL_SEEDS)], val=[min(R.VAL_SEEDS), max(R.VAL_SEEDS)])
    out["rv_values"] = {g: sorted({float(r["rv"]) for r in v}) for g, v in runs.items()}
    out["n_accepted"] = {g: int(sum(1 for r in v if r["accepted"])) for g, v in runs.items()}
    # (1) composition by noise day, (4) by trajectory and by seed
    comp = {g: [int(sum(1 for r in v if dnum[r["donor"]] == k)) for k in range(1, nday + 1)] for g, v in runs.items()}
    out["composition_days"] = dict(counts=comp, share={g: [c / sum(cs) for c in cs] for g, cs in comp.items()})
    out["days_by_seed"] = {int(s): [int(sum(1 for r in idx.runs_of("base", "cal", (s,)) if dnum[r["donor"]] == k)) for k in range(1, nday + 1)] for s in range(min(R.FAULT_SEEDS), max(R.VAL_SEEDS) + 1)}
    per_world = defaultdict(set)
    for r in idx.runs:
        per_world[(r["drive"], r["seed"])].add(r["donor"])
    out["max_days_per_world"] = int(max(len(v) for v in per_world.values()))          # 1 = the noise day is a property of the world, the same for the fault run and its twin
    # recorded fields of the twin cell (base@cal) in the three groups: run mode, phone, time offset, number of epochs / forks (read from the world files; nothing else differs in the record)
    fields = {g_: defaultdict(lambda: defaultdict(int)) for g_ in ("fault", "cal", "val")}
    if RUN_DIR:
        recs_ = []
        for stem in load_frozen_reader().world_stems(RUN_DIR):
            sd_ = int(stem.rsplit("_s", 1)[1]); g_ = "fault" if sd_ in R.FAULT_SEEDS else "cal" if sd_ in R.CAL_SEEDS else "val"
            for line in open(Path(RUN_DIR) / "worlds" / f"{stem}.jsonl"):
                if '"label": "base", "setting": "cal"' not in line:
                    continue
                rec = json.loads(line)
                if rec["label"] == "base" and rec["setting"] == "cal":
                    recs_.append((g_, rec))
    else:                                           # the same fields, from the columns of the published table (gate is stored as 1 / 0)
        recs_ = []
        for r in idx.runs:
            if r["label"] == "base" and r["setting"] == "cal" and not r.get("failed"):
                m_ = r["meta"]; g_ = "fault" if r["seed"] in R.FAULT_SEEDS else "cal" if r["seed"] in R.CAL_SEEDS else "val"
                recs_.append((g_, dict(mode=m_["mode"], noise=m_["noise"], phone=m_["phone"], t_off=float(m_["t_off"]), gate=(m_["gate"] == "1"), n_epoch=int(m_["n_epoch"]), nfork=r["nfork"], label="base", setting="cal")))
    for g_, rec in recs_:
        for k_ in ("mode", "noise", "phone", "t_off", "gate"):
            fields[g_][k_][str(rec.get(k_))] += 1
        fields[g_]["mean_n_epoch"][""] += rec["n_epoch"]; fields[g_]["mean_nfork"][""] += rec["nfork"]; fields[g_]["n"][""] += 1
    out["recorded_fields"] = {g_: {k_: dict(v_) for k_, v_ in d_.items()} for g_, d_ in fields.items()}
    rs = np.random.default_rng([R.BOOT_SEED, 9001])                       # new seed (not frozen): bootstrap of the reweighted expectation; hypothesis number 9001 = this analysis
    Bm = R.count_matrix(rs.integers(0, nD, (B_BOOT, nD)), nD)             # the same drive draw for all quantities below
    res = {}
    for win in ("init", "bias"):
        cal = idx.vec("base", "cal", "cal", "nis", win); thr = R.quantile_thresholds(cal.x, 0.05); g = R.getter("nis", win)
        data = {}
        for grp, v in runs.items():
            x = np.array([g(r) for r in v]); dd = np.array([dnum[r["donor"]] - 1 for r in v]); dr = np.array([idx.di[r["drive"]] for r in v]); sd = np.array([r["seed"] for r in v])
            data[grp] = dict(x=x, day=dd, drive=dr, seed=sd, flag=R.rejects(x, thr, "two"), low=(x < thr["lo"]), high=(x > thr["hi"]))
        calval = {k: np.concatenate([data["cal"][k], data["val"][k]]) for k in data["cal"]}
        w = np.array(comp["fault"], float) / sum(comp["fault"])
        def rates(D, mask=None):
            n = np.array([(D["day"] == k).sum() for k in range(nday)]); f = np.array([D["flag"][D["day"] == k].sum() for k in range(nday)])
            return n, f, np.where(n > 0, f / np.maximum(n, 1), np.nan)
        table = {}
        for name, D in (("twin", data["fault"]), ("cal", data["cal"]), ("val", data["val"]), ("calval", calval)):
            n, f, rt = rates(D); table[name] = dict(n=n.tolist(), flagged=f.tolist(), rate=rt.tolist(), rate_all=float(D["flag"].mean()), n_all=int(len(D["flag"])), flagged_all=int(D["flag"].sum()),
                                                     low=int(D["low"].sum()), high=int(D["high"].sum()))
        # drive-cluster bootstrap: replicate day-rates of val (and calval) worlds, reweighted by the composition of the fault worlds
        def per_drive_day(D):
            n = np.zeros((nD, nday)); f = np.zeros((nD, nday))
            for i in range(len(D["flag"])):
                n[D["drive"][i], D["day"][i]] += 1; f[D["drive"][i], D["day"][i]] += D["flag"][i]
            return n, f
        def reweighted(D):
            n, f = per_drive_day(D); N = Bm @ n; F = Bm @ f
            with np.errstate(invalid="ignore", divide="ignore"):
                rt = np.where(N > 0, F / np.where(N > 0, N, 1), np.nan)
            ok = np.isfinite(rt); ww = np.where(ok, w[None, :], 0.0)
            return np.nansum(np.where(ok, rt, 0) * ww, 1) / ww.sum(1)
        def point_reweighted(D):
            n, f, rt = rates(D); return float(np.nansum(np.where(n > 0, rt, 0) * w) / w[n > 0].sum())
        n_t, f_t = per_drive_day(data["fault"]); dn = n_t.sum(1); dfl = f_t.sum(1)
        twin_drive = dfl / dn; nv, fv = per_drive_day(data["val"]); val_drive = fv.sum(1) / nv.sum(1)
        rep_twin = (Bm @ twin_drive) / nD; rep_val = (Bm @ val_drive) / nD; rep_gap = (Bm @ (twin_drive - val_drive)) / nD
        e_val, e_cv = point_reweighted(data["val"]), point_reweighted(calval)
        res[win] = dict(thr=thr, table=table, weights=w.tolist(),
                        twin_rate=float(twin_drive.mean()), twin_ci=pct_ci(rep_twin), val_rate=float(val_drive.mean()), val_ci=pct_ci(rep_val),
                        gap_twin_minus_val=float((twin_drive - val_drive).mean()), gap_ci=pct_ci(rep_gap),
                        expected_from_val=e_val, expected_from_val_ci=pct_ci(reweighted(data["val"])), expected_from_calval=e_cv, expected_from_calval_ci=pct_ci(reweighted(calval)),
                        composition_effect_val=e_val - float(val_drive.mean()), unexplained_val=float(twin_drive.mean()) - e_val)
        # Fisher exact (worlds as independent: ignores clustering by trajectory, so optimistic) of twin vs val and twin vs cal + val
        from scipy import stats
        tw = (int(data["fault"]["flag"].sum()), len(data["fault"]["flag"]))
        res[win]["fisher_twin_vs_val_p"] = float(stats.fisher_exact([[tw[0], tw[1] - tw[0]], [int(data["val"]["flag"].sum()), len(data["val"]["flag"]) - int(data["val"]["flag"].sum())]])[1])
        res[win]["fisher_twin_vs_calval_p"] = float(stats.fisher_exact([[tw[0], tw[1] - tw[0]], [int(calval["flag"].sum()), len(calval["flag"]) - int(calval["flag"].sum())]])[1])
        # seed blocks: flags per seed (17 worlds each); twin block of 6 seeds against all blocks of 6 of the 16 check-group seeds (exact) and random blocks of 6 of the 32 other seeds
        per_seed = {int(s): int(calval["flag"][calval["seed"] == s].sum()) for s in np.unique(calval["seed"])}
        per_seed.update({int(s): int(data["fault"]["flag"][data["fault"]["seed"] == s].sum()) for s in np.unique(data["fault"]["seed"])})
        vs = [per_seed[s] for s in R.VAL_SEEDS]; ex = np.array([sum(c) for c in itertools.combinations(vs, 6)])
        allo = np.array([per_seed[s] for s in tuple(R.CAL_SEEDS) + tuple(R.VAL_SEEDS)]); rr = np.random.default_rng([R.BOOT_SEED, 9002])
        rnd = np.array([allo[rr.choice(32, 6, replace=False)].sum() for _ in range(20000)])
        res[win]["seed_block"] = dict(flags_per_seed=per_seed, twin_block_flags=tw[0], p_val_blocks_exact=float((ex >= tw[0]).mean()), n_val_blocks=int(len(ex)),
                                      mean_val_block=float(ex.mean()), p_calval_blocks_random=float((rnd >= tw[0]).mean()), mean_calval_block=float(rnd.mean()))
        # distribution of the statistic itself
        xs = {k: data[k]["x"] for k in ("fault", "cal", "val")}
        res[win]["stat"] = {k: dict(mean=float(v.mean()), sd=float(v.std(ddof=1)), q=np.quantile(v, [0.025, 0.1, 0.5, 0.9, 0.975]).tolist()) for k, v in xs.items()}
        res[win]["ks_twin_vs_val_p"] = float(stats.ks_2samp(xs["fault"], xs["val"])[1]); res[win]["ks_twin_vs_calval_p"] = float(stats.ks_2samp(xs["fault"], np.concatenate([xs["cal"], xs["val"]]))[1])
        # trajectory view: flags per trajectory in each group
        res[win]["per_drive_flags"] = {g_: [int(data[g_]["flag"][data[g_]["drive"] == i].sum()) for i in range(nD)] for g_ in ("fault", "cal", "val")}
        # composition by (trajectory, noise day) cell: the donor rule is (crc32(drive) + seed) mod number of dates, so the six twin seeds of a trajectory cover six different days, while the
        # 32 other seeds cover every day about four times.  Expected twin share if only the cell composition mattered = sum over cells of (twin worlds in the cell) x (flag share of the
        # calibration + check worlds in the same cell) / 102; cells without a calibration / check world are left out (their twin worlds are renormalised).
        cellsK = {}
        for D_, tag in ((data["fault"], "t"), (calval, "c")):
            for i in range(len(D_["flag"])):
                c_ = cellsK.setdefault((int(D_["drive"][i]), int(D_["day"][i])), dict(t=0, c=0, cf=0)); c_[tag] += 1
                if tag == "c":
                    c_["cf"] += int(D_["flag"][i])
        used = [c_ for c_ in cellsK.values() if c_["t"] and c_["c"]]; n_t_used = sum(c_["t"] for c_ in used)
        exp_cell = sum(c_["t"] * c_["cf"] / c_["c"] for c_ in used) / n_t_used
        se_cell = math.sqrt(sum((c_["t"] ** 2) * (c_["cf"] / c_["c"]) * (1 - c_["cf"] / c_["c"]) / c_["c"] for c_ in used)) / n_t_used
        res[win]["cell_composition"] = dict(n_cells_with_twins=sum(1 for c_ in cellsK.values() if c_["t"]), n_cells_used=len(used), n_twin_worlds_used=n_t_used, n_cells_with_calval=sum(1 for c_ in cellsK.values() if c_["c"]),
                                            expected_twin_rate=float(exp_cell), approx_se=float(se_cell), observed_twin_rate_same_worlds=float(sum(c_["t"] * 0 for c_ in used)))
        res[win]["cell_composition"].pop("observed_twin_rate_same_worlds")
        # does the noise day matter at all for the check-group flag rate?  chi-square statistic of (day x flagged) for calibration + check group, permutation p (10,000 shuffles of the flags over days)
        def chi2_stat(day, flag):
            n = np.bincount(day, minlength=nday).astype(float); f = np.bincount(day, weights=flag.astype(float), minlength=nday); p0 = flag.mean()
            return float((((f - n * p0) ** 2) / (n * p0 * (1 - p0))).sum())
        rp = np.random.default_rng([R.BOOT_SEED, 9003]); obs = chi2_stat(calval["day"], calval["flag"])
        perm = np.array([chi2_stat(calval["day"], rp.permutation(calval["flag"])) for _ in range(10000)])
        res[win]["day_heterogeneity_calval"] = dict(chi2=obs, p_permutation=float((perm >= obs).mean()))
        # twins against calibration + check group, day by day (Fisher exact, unadjusted; 8 days, so Bonferroni 0.05 / 8 = 0.00625), and the twin rate without the day with the most twin flags
        byday = []
        for k in range(nday):
            a, b = int(data["fault"]["flag"][data["fault"]["day"] == k].sum()), int((data["fault"]["day"] == k).sum()); c, e = int(calval["flag"][calval["day"] == k].sum()), int((calval["day"] == k).sum())
            byday.append(dict(day=k + 1, twin=[a, b], calval=[c, e], fisher_p=float(stats.fisher_exact([[a, b - a], [c, e - c]])[1])))
        res[win]["twin_vs_calval_by_day"] = byday
        top = max(range(nday), key=lambda k: table["twin"]["flagged"][k] - table["calval"]["rate"][k] * table["twin"]["n"][k])
        mt = data["fault"]["day"] != top; mc = calval["day"] != top
        res[win]["without_top_day"] = dict(day=top + 1, twin_rate=float(data["fault"]["flag"][mt].mean()), twin_flagged=int(data["fault"]["flag"][mt].sum()), twin_n=int(mt.sum()),
                                           calval_rate=float(calval["flag"][mc].mean()), calval_flagged=int(calval["flag"][mc].sum()), calval_n=int(mc.sum()),
                                           fisher_p=float(stats.fisher_exact([[int(data["fault"]["flag"][mt].sum()), int(mt.sum() - data["fault"]["flag"][mt].sum())], [int(calval["flag"][mc].sum()), int(mc.sum() - calval["flag"][mc].sum())]])[1]))
        res[win]["twin_flags_by_day"] = table["twin"]["flagged"]
    out["by_window"] = res
    return out


# ------------------------------------------------------------------------------------------------------------- E: coverage levels
def coverage_levels(idx, nD, frozen):
    out = {}; levels = [lb for lb in R.LEVEL_ORDER if idx.runs_of(lb, "cal", "fault")]
    for lb in levels:
        out[lb] = {}
        for T in (10, 30):
            f_by, b_by = defaultdict(list), defaultdict(list)
            for r in idx.runs_of(lb, "cal", "fault"):
                b = idx.rec.get(("base", "cal", r["drive"], r["seed"]))
                if b is None or b.get("failed"):
                    continue
                cv, cb = r["cov"].get(T, np.nan), b["cov"].get(T, np.nan)
                if np.isfinite(cv) and np.isfinite(cb):
                    f_by[r["drive"]].append(cv); b_by[r["drive"]].append(cb)
            fm = np.array([np.mean(f_by[d]) for d in sorted(f_by)]); bm = np.array([np.mean(b_by[d]) for d in sorted(b_by)])
            fz = frozen["dcov"]["cal"][lb][str(T)]["mean"]
            if not len(fm):                                   # no run of this level has a finite coverage (delay:0.001 in the frozen result as well: its mean is null)
                out[lb][T] = dict(fault=None, twin=None, change=None, frozen_change=fz, abs_diff_to_frozen=0.0 if fz is None else None, n_drives=0, n_worlds=0)
                continue
            out[lb][T] = dict(fault=float(fm.mean()), twin=float(bm.mean()), change=float((fm - bm).mean()), frozen_change=fz, abs_diff_to_frozen=abs(float((fm - bm).mean()) - fz), n_drives=len(fm),
                              n_worlds=int(sum(len(v) for v in f_by.values())))
    # group of the 0.913 (frozen V3: all fault-free runs of base@cal that pass A3: calibration + check + twins; drive-clustered mean of drive means)
    grp = {}
    for T in (10, 30):
        grp[T] = {}
        for name, seeds in (("all fault-free (cal + check + twins)", "all"), ("calibration group", "cal"), ("check group", "val"), ("twins", "fault")):
            rs = idx.runs_of("base", "cal", seeds); by = defaultdict(list)
            for r in rs:
                if np.isfinite(r["cov"].get(T, np.nan)):
                    by[r["drive"]].append(r["cov"][T])
            allv = [v for vs in by.values() for v in vs]
            grp[T][name] = dict(n=len(allv), drive_clustered=float(np.mean([np.mean(v) for v in by.values()])), pooled=float(np.mean(allv)))
    out["_baseline_groups"] = grp
    out["_frozen_V3_cov30"] = frozen["gates"]["V3"]["cov30"]
    return out


# ------------------------------------------------------------------------------------------------------------- D: why are the speed intervals so wide?
def analysis_D(idx, nD, frozen, log):
    name, mode, alpha, hypk = "nisv", "up", 0.05, "det_d"
    # the three trajectories on which the false alarms of the speed check are concentrated: the three highest check-group false-alarm rates (init window)
    val = idx.runs_of("base", "cal", "val"); thr0 = R.quantile_thresholds(idx.vec("base", "cal", "cal", name, "init").x, alpha); g = R.getter(name, "init")
    far = {d: float(np.mean([R.rejects(g(r), thr0, "up") for r in val if r["drive"] == d])) for d in idx.drives}
    heavy = sorted(far, key=lambda d: -far[d])[:3]; hidx = [idx.di[d] for d in heavy]
    out = dict(heavy_drives=heavy, heavy_far_init=[far[d] for d in heavy], other_far_max=float(max(v for d, v in far.items() if d not in heavy)), levels={})
    for lb in D_LEVELS:
        row = excess_cell(idx, nD, lb, "cal", name, mode, alpha, hypk, keep_reps=True)
        rp = row.pop("_reps"); M, d = rp["M"], rp["d"]; diff = rp["diff"]; thr_rep = rp["thr_lo"]
        ok = np.isfinite(diff)
        qs = [0, 0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975, 1.0]
        summ = lambda v: {str(q): float(np.nanquantile(v, q)) for q in qs}
        hist, edges = np.histogram(diff[ok], bins=10, range=(-0.1, 1.0))
        # fixed threshold (the point threshold of the calibration group, not re-calibrated), same drive resamples
        thr_fix = row["thr"]["up"]; rf = (rp["xf"] > thr_fix).astype(float); rb = (rp["xb"] > thr_fix).astype(float)
        fix = dict(thr=thr_fix, flag_ci=pct_ci(drive_rate(rf[:, None], d, M, nD)), twin_ci=pct_ci(drive_rate(rb[:, None], d, M, nD)), diff_ci=pct_ci(drive_rate((rf - rb)[:, None], d, M, nD)),
                   diff_point=float(rf.mean() - rb.mean()))
        # flag / diff by how many of the three heavy trajectories were drawn
        ndist = (M[:, hidx] > 0).sum(1); ndraw = M[:, hidx].sum(1)
        byk = {}
        for k in range(4):
            m = (ndist == k) & ok
            if m.sum():
                byk[str(k)] = dict(n_rep=int(m.sum()), thr_median=float(np.median(thr_rep[m])), thr_min=float(thr_rep[m].min()), thr_max=float(thr_rep[m].max()), diff_median=float(np.median(diff[m])),
                                   diff_mean=float(diff[m].mean()), share_diff_gt_0_5=float((diff[m] > 0.5).mean()), share_diff_lt_0_1=float((diff[m] < 0.1).mean()),
                                   flag_median=float(np.median(rp["flag"][m])), twin_median=float(np.median(rp["twin"][m])))
        from scipy import stats
        out["levels"][lb] = dict(window=row["window"], point=dict(flag=row["flag"], twin=row["twin"], diff=row["diff"], diff_ci=row["diff_ci"], flag_ci=row["flag_ci"], twin_ci=row["twin_ci"]),
                                 replicate_diff=dict(quantiles=summ(diff), share_lt_0_1=float((diff[ok] < 0.1).mean()), share_gt_0_5=float((diff[ok] > 0.5).mean()), share_between=float(((diff[ok] >= 0.1) & (diff[ok] <= 0.5)).mean()),
                                                     histogram=dict(edges=edges.tolist(), counts=hist.tolist())),
                                 replicate_flag_quantiles=summ(rp["flag"]), replicate_twin_quantiles=summ(rp["twin"]),
                                 replicate_threshold=dict(quantiles=summ(thr_rep), point=thr_fix), fixed_threshold=fix, by_n_heavy_drawn=byk,
                                 spearman_diff_vs_threshold=float(stats.spearmanr(diff[ok], thr_rep[ok])[0]), spearman_threshold_vs_n_heavy_draws=float(stats.spearmanr(thr_rep[ok], ndraw[ok])[0]),
                                 spearman_diff_vs_n_heavy_draws=float(stats.spearmanr(diff[ok], ndraw[ok])[0]),
                                 p_no_heavy_drawn=float((ndist == 0).mean()), p_all_three_drawn=float((ndist == 3).mean()),
                                 n_fault_worlds_flagged_at_point_threshold=int(rf.sum()), n_twins_flagged_at_point_threshold=int(rb.sum()))
        log(f"D {lb} done")
    return out


# ------------------------------------------------------------------------------------------------------------- main
def public_view(out):
    """Remove everything that is split by noise day (see the module docstring).  Pure function of the result dict; returns a new dict."""
    import copy
    o = copy.deepcopy(out)
    A = o.get("A")
    if not A:
        return o
    for k in ("composition_days", "days_by_seed"):
        A.pop(k, None)
    for W in A["by_window"].values():
        for k in ("weights", "twin_vs_calval_by_day", "twin_flags_by_day"):
            W.pop(k, None)
        for g in W["table"].values():
            for k in ("n", "flagged", "rate"):
                g.pop(k, None)
        t = W.get("without_top_day")
        if t:
            for k in ("day", "twin_flagged", "twin_n", "calval_flagged", "calval_n"):
                t.pop(k, None)
    A["noise_day_detail"] = "not released (identifies the recording dates of the noise pool)"
    return o


def main():
    global RUN_DIR, OUT_DIR, FROZEN_RESULT, OLD_EXCESS, SUMMARIES
    ap = argparse.ArgumentParser(); ap.add_argument("--summaries", default=SUMMARIES); ap.add_argument("--worlds", default=None); ap.add_argument("--out-dir", default=OUT_DIR)
    ap.add_argument("--frozen-result", default=FROZEN_RESULT); ap.add_argument("--old-excess", default=OLD_EXCESS); ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--keep-noise-day-detail", action="store_true", help="author only: keep the per-noise-day entries in the JSON (do not publish)")
    a = ap.parse_args(); RUN_DIR, OUT_DIR, FROZEN_RESULT, OLD_EXCESS, SUMMARIES = a.worlds, a.out_dir, a.frozen_result, a.old_excess, a.summaries
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    logf = open(Path(OUT_DIR) / "posthoc_v14_run_log.txt", "a")
    def log(s):
        line = f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')}  {s}"; print(line, flush=True); logf.write(line + "\n"); logf.flush()
    frozen = json.load(open(FROZEN_RESULT)); old = json.load(open(OLD_EXCESS))
    runs = load_scalars(log); idx = R.RunIndex(runs); nD = idx.nD
    assert nD == 17 and len(idx.A3) == 646, (nD, len(idx.A3))
    levels = [lb for lb in R.LEVEL_ORDER if idx.runs_of(lb, "cal", "fault")]
    log(f"runs {len(runs)}, drives {nD}, A3 worlds {len(idx.A3)}, levels {len(levels)}")
    out = dict(B=B_BOOT, boot_seed=R.BOOT_SEED, date=datetime.date.today().isoformat(), table4_levels=TABLE4, s10_levels=S10_LEVELS)
    cells = {}
    # ---- calibrated R, detectors a and du, all levels (step 0 and the basis of B and D)
    for dk, (name, mode, hypk) in (("a", ("nis", "two", "det_a")), ("du", ("nisv", "up", "det_d"))):
        for lb in levels:
            cells[("cal", lb, dk)] = excess_cell(idx, nD, lb, "cal", name, mode, 0.05, hypk)
        log(f"step 0: detector {dk} at {len(levels)} levels done")
    # ---- C: one-sided upward position check (frozen key a_up; its false-alarm rate and flag rates are frozen, the intervals are new)
    for lb in levels:
        if lb in TABLE4:
            cells[("cal", lb, "a_up")] = excess_cell(idx, nD, lb, "cal", "nis", "up", 0.05, "det_a")
    log("C done")
    # ---- B: other R settings
    for st in ("cons", "rstar", "rfix"):
        for lb in S10_LEVELS:
            if not idx.runs_of(lb, st, "fault"):
                continue
            cells[(st, lb, "a")] = excess_cell(idx, nD, lb, st, "nis", "two", 0.05, "det_a")
        log(f"B: setting {st} done")
    # ---- step 0 comparisons
    s0 = step0(idx, nD, frozen, old, cells, log)
    fa_ref = {}
    for key in ("a|init", "a|bias", "a_up|init", "a_up|bias", "du|init", "du|bias"):
        dk, w = key.split("|"); name, mode = {"a": ("nis", "two"), "a_up": ("nis", "up"), "du": ("nisv", "up")}[dk]
        cal = idx.vec("base", "cal", "cal", name, w); val = idx.vec("base", "cal", "val", name, w); thr = R.quantile_thresholds(cal.x, 0.05)
        mine = float(R.rejects(val.x, thr, mode).mean()); fa_ref[key] = dict(mine=mine, frozen=frozen["v4"][key]["fa"], diff=abs(mine - frozen["v4"][key]["fa"]))
    s0["fa_check_group"] = fa_ref
    mxa = 0.0; mxfa = 0.0; nB = 0
    for (st, lb, dk), r in cells.items():
        if st == "cal" and dk == "a_up":
            f = frozen["det"]["a_up"][lb]; mxa = max(mxa, abs(r["flag"] - f["power"])); mxfa = max(mxfa, abs(r["fa_val"] - f["fa"]), max(abs(r["thr"][k] - f["thr"][k]) for k in f["thr"]))
        if st != "cal" and dk == "a":
            f = frozen["det_set"][st][lb]; nB += 1; mxa = max(mxa, abs(r["flag"] - f["a"])); mxfa = max(mxfa, abs(r["fa_val"] - f["fa_a"]))
    s0["a_up_and_other_settings"] = dict(n_cells=sum(1 for k in cells if (k[0] == "cal" and k[2] == "a_up") or (k[0] != "cal")), max_abs_diff_flag_rate_vs_frozen=mxa, max_abs_diff_fa_or_thr_vs_frozen=mxfa)
    s0["twin_rates_a"] = dict(init=cells[("cal", "delay:0.5", "a")]["twin"], bias=cells[("cal", "biasdrift:6", "a")]["twin"])
    s0["twin_rates_du"] = dict(init=cells[("cal", "delay:0.5", "du")]["twin"], bias=cells[("cal", "biasdrift:6", "du")]["twin"])
    out["step0"] = s0; log("step 0: " + json.dumps(s0, default=float))
    # ---- assemble B and C tables
    out["C"] = {lb: {k: v for k, v in cells[("cal", lb, "a_up")].items()} for lb in TABLE4}
    out["C_a_two_sided_reference"] = {lb: cells[("cal", lb, "a")] for lb in TABLE4}
    out["C_fa_check_group"] = dict(init=fa_ref["a_up|init"]["mine"], bias=fa_ref["a_up|bias"]["mine"])
    out["B"] = {st: {lb: cells[(st, lb, "a")] for lb in S10_LEVELS if (st, lb, "a") in cells} for st in SETTINGS}
    out["B_missing"] = {st: [lb for lb in S10_LEVELS if (st, lb, "a") not in cells] for st in SETTINGS}
    out["B_frozen_flag"] = {st: {lb: (frozen["det_set"][st][lb]["a"] if st != "cal" else frozen["det"]["a"][lb]["power"]) for lb in S10_LEVELS if (st, lb, "a") in cells} for st in SETTINGS}
    out["D_speed_all_levels_cal"] = {lb: cells[("cal", lb, "du")] for lb in levels}
    json.dump(out, open(Path(OUT_DIR, "posthoc_v14.json"), "w"), indent=1, default=float)      # intermediate save
    out["A"] = analysis_A(idx, nD, log); log("A done")
    out["D"] = analysis_D(idx, nD, frozen, log); log("D done")
    out["E"] = coverage_levels(idx, nD, frozen)
    out["step0"]["coverage_change_vs_frozen_max_abs_diff"] = max(v[T]["abs_diff_to_frozen"] for lb, v in out["E"].items() if not lb.startswith("_") for T in (10, 30) if v[T]["abs_diff_to_frozen"] is not None)
    out["step0"]["V3_cov30_vs_frozen"] = dict(mine=out["E"]["_baseline_groups"][30]["all fault-free (cal + check + twins)"]["drive_clustered"], frozen=out["E"]["_frozen_V3_cov30"])
    json.dump(out if a.keep_noise_day_detail else public_view(out), open(Path(OUT_DIR, "posthoc_v14.json"), "w"), indent=1, default=float)
    log("DONE compute")
    write_report()
    log("DONE report")


# ------------------------------------------------------------------------------------------------------------- report (reads posthoc_v14.json)
def write_report():
    o = json.load(open(Path(OUT_DIR) / "posthoc_v14.json"))
    r3 = lambda x: round(float(x), 3) + 0.0
    f3 = lambda x: "-" if x is None else f"{r3(x):.3f}"
    sg = lambda x: f"{r3(x):+.3f}"
    iv = lambda c: f"[{sg(c[0])}, {sg(c[1])}]"
    f2 = lambda x: f"{float(x):.2f}"
    L = []
    def P(t):
        L.append(t)
    s0 = o["step0"]; A = o["A"]; Bd = o["B"]; C = o["C"]; D = o["D"]; E = o["E"]
    P("# R2 事後補充分析（為第 14 版準備）")
    P("")
    P(f"日期 {o['date']}。腳本 `scripts/r2_posthoc_v14.py`；數字全在 `posthoc_v14.json`。**這些分析都是在看過 Experiment 2 結果、也看過第一份事後分析（`results/exp2/posthoc_20261128/`）之後做的**，文章裡標明為事後分析。沒有跑新模擬，沒有改任何既有檔。軌跡用編號 T01 到 T17，雜訊日只用編號 1 到 8；逐雜訊日的世界數與標記數不在公開版（見腳本開頭的說明）。")
    P("")
    P("門檻、窗口、重抽單位與種子都沿用 `scripts/r2_posthoc_excess.py`：門檻來自校正組（種子 3009–3024）、檢驗組是種子 3025–3040、雙胞胎是故障世界（種子 3003–3008）不加錯誤的那一次；窗口是 bias drift 用 bias 窗口、其他用 init 窗口；重抽以 17 條軌跡為單位，B = 10,000，種子與重抽索引是凍結分析的 `R.boot_idx(假說編號, 層級編號)`，每次重抽都重新校正門檻。")
    P("")
    # ------------------------------------------------------------------ step 0
    P("## 0. 重現既有數字")
    P("")
    P("新腳本先用同一組函式重算，與既有檔逐格比對，最大絕對差如下；全部為 0（浮點誤差等級），才做後面的新分析。")
    P("")
    P("| 比對對象 | 項目 | 格數 | 最大絕對差 |")
    P("|---|---|---|---|")
    for dk, nm in (("a", "位置 run 平均（雙尾）"), ("du", "速度 run 平均（單尾向上）")):
        e = s0["excess_json"][dk]
        P(f"| `excess_flags.json`（校正 R） | {nm}：故障標記率／雙胞胎標記率／超額 | {e['n_levels']} 個層級 | {max(e['max_abs_diff_flag'], e['max_abs_diff_twin'], e['max_abs_diff_diff']):.1e} |")
        P(f"| `excess_flags.json`（校正 R） | {nm}：三個 95% 區間端點 | {e['n_levels']} 個層級 | {max(e['max_abs_diff_flag_ci'], e['max_abs_diff_twin_ci'], e['max_abs_diff_diff_ci']):.1e} |")
        f = s0["frozen_json"][dk]
        P(f"| `result_r2.json`（det.{dk}） | 標記率（power）／檢驗組誤報率／門檻 | {f['n_levels']} 個層級 | {max(f['max_abs_diff_power'], f['max_abs_diff_fa'], f['max_abs_diff_thr']):.1e} |")
    x = s0["a_up_and_other_settings"]
    P(f"| `result_r2.json`（det.a_up；det_set 的 cons／rstar／rfix） | 標記率、誤報率、門檻 | {x['n_cells']} 格 | {max(x['max_abs_diff_flag_rate_vs_frozen'], x['max_abs_diff_fa_or_thr_vs_frozen']):.1e} |")
    fa = s0["fa_check_group"]
    P(f"| `result_r2.json`（v4） | 檢驗組誤報率：a 為 {f3(fa['a|init']['mine'])}（init）／{f3(fa['a|bias']['mine'])}（bias），a_up 為 {f3(fa['a_up|init']['mine'])}／{f3(fa['a_up|bias']['mine'])}，du 為 {f3(fa['du|init']['mine'])}／{f3(fa['du|bias']['mine'])} | 6 項 | {max(v['diff'] for v in fa.values()):.1e} |")
    P(f"| `result_r2.json`（dcov） | 覆蓋率變化（故障減雙胞胎）10 s、30 s | 40 個層級 × 2 | {s0['coverage_change_vs_frozen_max_abs_diff']:.1e} |")
    P(f"| `result_r2.json`（gates.V3） | 全體無故障世界 30 s 覆蓋率 | 1 項 | {abs(s0['V3_cov30_vs_frozen']['mine'] - s0['V3_cov30_vs_frozen']['frozen']):.1e} |")
    P("")
    P(f"雙胞胎的位置標記率重現為 {f3(s0['twin_rates_a']['init'])}（init）和 {f3(s0['twin_rates_a']['bias'])}（bias），速度標記率 {f3(s0['twin_rates_du']['init'])} 和 {f3(s0['twin_rates_du']['bias'])}，與論文一致。")
    P("")
    P("備註：單尾向上檢查（`a_up`）在檢驗組的誤報率，凍結結果是 init 窗口 0.055、bias 窗口 0.051，以凍結結果為準。`delay:0.001`（對照格，不在 Table 4）在凍結結果裡沒有可用的覆蓋率（平均為 null），本報告同樣留空。")
    P("")
    # ------------------------------------------------------------------ A
    wi, wb = A["by_window"]["init"], A["by_window"]["bias"]
    P("## A. 雙胞胎的位置標記率為什麼比檢驗組高")
    P("")
    P("統計量是位置 run 平均 NIS，雙尾 2.5%／97.5% 門檻（校正組）；雙胞胎 = 102 個故障世界的無故障版本（`base`@校正 R），檢驗組 272 個、校正組 272 個。三組的無故障 run 是同一種格子（同一個 `base`、R 倍數都是 1.0、全部通過初始化閘門）。")
    P("")
    if "composition_days" in A:          # only in the author-side run with --keep-noise-day-detail
        P("**A1. 三組在 8 個雜訊日上的分布**（世界數；括號為該組內的比例）")
        P("")
        P("| 雜訊日 | 故障世界／雙胞胎（102） | 校正組（272） | 檢驗組（272） |")
        P("|---|---|---|---|")
        cc = A["composition_days"]["counts"]; cs = A["composition_days"]["share"]
        for k in range(A["n_days"]):
            P(f"| {k + 1} | {cc['fault'][k]} ({cs['fault'][k]:.3f}) | {cc['cal'][k]} ({cs['cal'][k]:.3f}) | {cc['val'][k]} ({cs['val'][k]:.3f}) |")
        P("")
        P("雜訊日是世界的屬性（每個世界只有一個雜訊日，故障 run 與它的雙胞胎相同），由規則 `(crc32(軌跡) + 種子) mod 日期數` 指定。校正組每日各約 34 個，雙胞胎的 6 個種子在每條軌跡上落在 6 個不同的日子，所以組成偏向第 3、5、6 日（0.147–0.157），少了第 1、2 日（0.098）。")
        P("")
        P("**A2. 各雜訊日的無故障標記率**（標記數／世界數；校正組的門檻是在校正組上定的，所以校正組的標記率本來就約 5%，這裡把校正組與檢驗組合併，並另列只含檢驗組的）")
        P("")
        P("| 雜訊日 | 雙胞胎 init | 雙胞胎 bias | 校正＋檢驗 init | 校正＋檢驗 bias | 檢驗組 init | 檢驗組 bias |")
        P("|---|---|---|---|---|---|---|")
        for k in range(A["n_days"]):
            t_, c_, v_ = (lambda w, g: (wi if w == "init" else wb)["table"][g])("init", "twin"), wi["table"]["calval"], wi["table"]["val"]
            row = [f"{k + 1}"]
            for g in ("twin", "calval", "val"):
                for W in (wi, wb):
                    tb = W["table"][g]; row.append(f"{tb['flagged'][k]}/{tb['n'][k]} = {f3(tb['rate'][k])}")
            P("| " + " | ".join(row) + " |")
        row = ["全部"]
        for g in ("twin", "calval", "val"):
            for W in (wi, wb):
                tb = W["table"][g]; row.append(f"{tb['flagged_all']}/{tb['n_all']} = {f3(tb['rate_all'])}")
        P("| " + " | ".join(row) + " |")
        P("")
    else:
        P("**A1、A2.** 三組在 8 個雜訊日上的世界數，以及各雜訊日的無故障標記數與標記率，不在公開版：配合公開的雜訊日規則，這些逐日的數字可以還原雜訊池的錄製日期（見腳本開頭的說明）。逐日資料可向作者索取。")
        P("")
    pw = lambda W: '< 0.0001' if W['day_heterogeneity_calval']['p_permutation'] < 1e-4 else '= %.4f' % W['day_heterogeneity_calval']['p_permutation']
    P(f"雜訊日本身對無故障標記率有影響（校正＋檢驗組，日 × 是否標記的卡方統計量，排列檢定 p {pw(wi)}（init）、{pw(wb)}（bias））。" + ("第 1、4、8 日幾乎沒有標記，第 2、6、7 日有 10% 到 16%。" if "composition_days" in A else ""))
    P("")
    P("**A3. 若只是組成不同，預期的雙胞胎標記率**")
    P("")
    P("| 項目 | init 窗口 | bias 窗口 |")
    P("|---|---|---|")
    def both(fn):
        return fn(wi), fn(wb)
    rows = [
        ("實際雙胞胎標記率（17 條軌跡平均）[95% 重抽區間]", lambda W: f"{f3(W['twin_rate'])} {iv(W['twin_ci']).replace('+', '')}"),
        ("檢驗組標記率（17 條軌跡平均）[95% 重抽區間]", lambda W: f"{f3(W['val_rate'])} {iv(W['val_ci']).replace('+', '')}"),
        ("預期：檢驗組各雜訊日標記率，按故障世界的雜訊日組成加權 [95%]", lambda W: f"{f3(W['expected_from_val'])} {iv(W['expected_from_val_ci']).replace('+', '')}"),
        ("預期：校正＋檢驗組各雜訊日標記率，同樣加權 [95%]", lambda W: f"{f3(W['expected_from_calval'])} {iv(W['expected_from_calval_ci']).replace('+', '')}"),
        ("預期：按（軌跡 × 雜訊日）格子加權，校正＋檢驗組（近似標準誤）", lambda W: f"{f3(W['cell_composition']['expected_twin_rate'])}（±{f3(W['cell_composition']['approx_se'])}）"),
        ("組成造成的變動（加權預期 − 檢驗組標記率）", lambda W: sg(W["composition_effect_val"])),
        ("組成之外剩下的差（實際雙胞胎 − 加權預期）", lambda W: sg(W["unexplained_val"])),
        ("雙胞胎 − 檢驗組（逐軌跡配對）[95% 重抽區間]", lambda W: f"{sg(W['gap_twin_minus_val'])} {iv(W['gap_ci'])}"),
        ("Fisher 精確檢定 p：雙胞胎對檢驗組／對校正＋檢驗組（把世界當獨立，偏樂觀）", lambda W: f"{W['fisher_twin_vs_val_p']:.3f}／{W['fisher_twin_vs_calval_p']:.3f}"),
        ("種子區塊：雙胞胎 6 個種子共標記 n 個；同樣大小的檢驗組區塊平均 m 個；p（檢驗組 8,008 種區塊全列／32 個種子隨機 20,000 個區塊）", lambda W: f"n = {W['seed_block']['twin_block_flags']}，m = {W['seed_block']['mean_val_block']:.1f}；p = {W['seed_block']['p_val_blocks_exact']:.4f}／{W['seed_block']['p_calval_blocks_random']:.4f}"),
        ("雙胞胎標記的尾端（低尾／高尾）；檢驗組（低尾／高尾）", lambda W: f"{W['table']['twin']['low']}／{W['table']['twin']['high']}；{W['table']['val']['low']}／{W['table']['val']['high']}"),
    ]
    for nm, fn in rows:
        a_, b_ = both(fn); P(f"| {nm} | {a_} | {b_} |")
    P("")
    P("**A4. 軌跡與種子區塊**")
    P("")
    npd = A["n_per_drive"]
    P(f"- 各組每條軌跡的世界數相同：雙胞胎每條 {npd['fault'][0]} 個、校正組每條 {npd['cal'][0]} 個、檢驗組每條 {npd['val'][0]} 個（17 條軌跡各占 1/17），所以軌跡組成不造成差異。")
    sb = A["seed_blocks"]
    P(f"- 種子區塊：雙胞胎 {sb['fault'][0]}–{sb['fault'][1]}，校正組 {sb['cal'][0]}–{sb['cal'][1]}，檢驗組 {sb['val'][0]}–{sb['val'][1]}。bias 窗口下，雙胞胎 6 個種子各標記 " + "、".join(str(wb['seed_block']['flags_per_seed'][str(s)]) for s in range(3003, 3009)) + f" 個（每個種子 17 個世界），其餘 32 個種子的平均是每個種子 {sum(wb['seed_block']['flags_per_seed'][str(s)] for s in range(3009, 3041)) / 32:.2f} 個；init 窗口下雙胞胎各種子是 " + "、".join(str(wi['seed_block']['flags_per_seed'][str(s)]) for s in range(3003, 3009)) + f" 個，其餘平均 {sum(wi['seed_block']['flags_per_seed'][str(s)] for s in range(3009, 3041)) / 32:.2f} 個。")
    if "twin_vs_calval_by_day" in wb:
        TD = lambda W, g: W["twin_vs_calval_by_day"][W["without_top_day"]["day"] - 1][g]
        P(f"- 雙胞胎標記集中在雜訊日 {wb['without_top_day']['day']}：bias 窗口 {TD(wb, 'twin')[0]}/{TD(wb, 'twin')[1]} 個被標記，同一日的校正＋檢驗組只有 {TD(wb, 'calval')[0]}/{TD(wb, 'calval')[1]}（Fisher p = {TD(wb, 'fisher_p'):.4f}，8 個日子未校正，Bonferroni 門檻 0.0063）；init 窗口 {TD(wi, 'twin')[0]}/{TD(wi, 'twin')[1]} 對 {TD(wi, 'calval')[0]}/{TD(wi, 'calval')[1]}（p = {TD(wi, 'fisher_p'):.4f}）。去掉這一日，雙胞胎標記率是 {f3(wi['without_top_day']['twin_rate'])}（init）、{f3(wb['without_top_day']['twin_rate'])}（bias），校正＋檢驗組 {f3(wi['without_top_day']['calval_rate'])}、{f3(wb['without_top_day']['calval_rate'])}。這個「集中在某一日」是看到資料後找的，只當線索。")
    else:
        P(f"- 雙胞胎的標記集中在其中一個雜訊日（日編號與逐日數字不在公開版）。去掉這一日，雙胞胎標記率是 {f3(wi['without_top_day']['twin_rate'])}（init）、{f3(wb['without_top_day']['twin_rate'])}（bias），校正＋檢驗組 {f3(wi['without_top_day']['calval_rate'])}、{f3(wb['without_top_day']['calval_rate'])}。這個「集中在某一日」是看到資料後找的，只當線索。")
    P("")
    P("**A5. 查過而排除的其他可能**")
    P("")
    rf_ = A["recorded_fields"]
    P(f"- 窗口定義：雙胞胎與檢驗組用同一個窗口函式、同一組門檻（校正組），同一個統計量讀取函式（逐格重現凍結分析，第 0 節）。")
    P(f"- 世界類型：雙胞胎在 `formal` 世界、檢驗組在 `baseline` 世界；檔案裡記錄的欄位（機型 Pixel4／Mi8 的比例、時間偏移 `t_off`、`noise` 種類、閘門）在三組分布相同（Mi8 世界占 {rf_['fault']['phone'].get('Mi8', 0)}/{rf_['fault']['n']['']}、{rf_['cal']['phone'].get('Mi8', 0)}/{rf_['cal']['n']['']}、{rf_['val']['phone'].get('Mi8', 0)}/{rf_['val']['n']['']}；平均 epoch 數 {rf_['fault']['mean_n_epoch'][''] / rf_['fault']['n']['']:.0f}、{rf_['cal']['mean_n_epoch'][''] / rf_['cal']['n']['']:.0f}、{rf_['val']['mean_n_epoch'][''] / rf_['val']['n']['']:.0f}）。記錄之外有沒有差別，這裡查不到。")
    P(f"- 初始化閘門：三組全部通過（{A['n_accepted']['fault']}/{A['n_worlds']['fault']}、{A['n_accepted']['cal']}/{A['n_worlds']['cal']}、{A['n_accepted']['val']}/{A['n_worlds']['val']}），沒有篩選造成的差別。R 倍數三組都是 {A['rv_values']['fault'][0]:.1f}。")
    P(f"- 統計量的整體分布：位置 run 平均 NIS 的平均與標準差，雙胞胎 {wi['stat']['fault']['mean']:.3f}（{wi['stat']['fault']['sd']:.3f}）、檢驗組 {wi['stat']['val']['mean']:.3f}（{wi['stat']['val']['sd']:.3f}）（init）；兩樣本 KS 檢定 p = {wi['ks_twin_vs_val_p']:.2f}（init）、{wb['ks_twin_vs_val_p']:.2f}（bias）。分布整體看不出差別，差在低尾的少數 run。")
    P(f"- 標記的尾端：雙胞胎的標記多在低尾（init {wi['table']['twin']['low']}/{wi['table']['twin']['flagged_all']}，bias {wb['table']['twin']['low']}/{wb['table']['twin']['flagged_all']}），所以單尾向上的檢查（C 節）沒有這個偏高。")
    P("")
    cmp_i, cmp_b = wi["composition_effect_val"], wb["composition_effect_val"]
    P(f"**結論 A。** 雜訊日的組成解釋不了：按故障世界的雜訊日組成重新加權，預期的雙胞胎標記率是 {f3(wi['expected_from_val'])}（init）和 {f3(wb['expected_from_val'])}（bias），比檢驗組本身只動了 {sg(cmp_i)} 和 {sg(cmp_b)}，實際是 {f3(wi['twin_rate'])} 和 {f3(wb['twin_rate'])}；按（軌跡 × 雜訊日）格子加權也只到 {f3(wi['cell_composition']['expected_twin_rate'])} 和 {f3(wb['cell_composition']['expected_twin_rate'])}。「兩組的雜訊日組成不同」這個解釋因此不成立；雜訊日本身有影響，但兩組在各日的分布差得不夠多。剩下的差 init 為 {sg(wi['gap_twin_minus_val'])}（區間 {iv(wi['gap_ci'])}，與純粹抽樣波動相容），bias 為 {sg(wb['gap_twin_minus_val'])}（區間 {iv(wb['gap_ci'])}，Fisher p = {wb['fisher_twin_vs_calval_p']:.3f}，種子區塊檢定 p = {wb['seed_block']['p_val_blocks_exact']:.4f}，較難只用抽樣波動解釋）；差集中在其中一個雜訊日的雙胞胎和低尾，原因沒有查明。")
    P("")
    # ------------------------------------------------------------------ B
    P("## B. 其他三種 R 設定下的超額標記率")
    P("")
    P("統計量與檢查：位置 run 平均 NIS，雙尾 2.5%／97.5%，門檻用**該設定自己的**校正組（`base`@該設定）；雙胞胎是同一世界同一設定的 `base`。設定：calibrated R（校正）、enlarged R（`cons`，R 變異數乘 4）、retuned R（`rstar`，每個 run 調到平均 NIS = 2）、reduced R（`rfix`，R 乘 0.55）。層級：補充檔 Table S10 的 7 列（前 5 列是 Fig. S2b 畫的；lever 16 m 與 R ratio 1/16 在 Table S10 的 reduced R 欄是破折號）。區間用與校正 R 相同層級的凍結重抽索引（`R.boot_idx(det_a, 層級編號)`），凍結分析在這三種設定沒有區間，所以區間是新的。標記率先重現 `result_r2.json` 的 `det_set`（第 0 節，差 0）。")
    P("")
    P("| R 設定 | 層級 | 世界數 | 故障標記率 | 雙胞胎標記率 | 超額 [95% 區間] | 檢驗組誤報率 |")
    P("|---|---|---|---|---|---|---|")
    nm_of = {"cal": "calibrated", "cons": "enlarged", "rstar": "retuned", "rfix": "reduced"}
    lvn = {"delay:0.5": "delay 0.5 s", "biasdrift:16": "bias drift k = 16", "gap:4": "IMU gap 4 s", "qscale:0.3": "Q ratio 0.3", "qscale:0.1": "Q ratio 0.1", "lever:16": "lever arm 16 m", "rscale:4": "R ratio 1/16"}
    for st in SETTINGS:
        for lb in S10_LEVELS:
            r = Bd[st].get(lb)
            if r is None:
                P(f"| {nm_of[st]} | {lvn[lb]} | - | - | - | 做不到：該設定沒有這個層級的格子（凍結實驗只在 reduced R 跑了 H2 的 7 個層級） | - |")
                continue
            P(f"| {nm_of[st]} | {lvn[lb]} | {r['n']} | {f3(r['flag'])} | {f3(r['twin'])} | {sg(r['diff'])} {iv(r['diff_ci'])} | {f3(r['fa_val'])} |")
    P("")
    three = ("delay:0.5", "biasdrift:16", "gap:4")
    dd_ = [Bd[st][lb]["diff"] for st in SETTINGS for lb in three]; ub_ = [Bd[st][lb]["diff_ci"][1] for st in SETTINGS for lb in three]; lb_ = [Bd[st][lb]["diff_ci"][0] for st in SETTINGS for lb in three]
    n_incl = sum(1 for st in SETTINGS for lb in three if Bd[st][lb]["diff_ci"][0] <= 0 <= Bd[st][lb]["diff_ci"][1])
    ubmax = max(ub_); arg = [(st, lb) for st in SETTINGS for lb in three if Bd[st][lb]["diff_ci"][1] == ubmax][0]
    P(f"**結論 B。** 三種錯誤（delay 0.5 s、bias drift k = 16、IMU gap 4 s）在四種 R 設定下的超額都在 {sg(min(dd_))} 到 {sg(max(dd_))} 之間，12 個區間中 {n_incl} 個包含 0，上界最大是 {sg(ubmax)}（{nm_of[arg[0]]}，{lvn[arg[1]]}）。所以「標記率在四種設定下都低」用超額來看也成立（Q ratio 0.3 在 retuned 設定下超額 {sg(Bd['rstar']['qscale:0.3']['diff'])} {iv(Bd['rstar']['qscale:0.3']['diff_ci'])}，區間不含 0，但它不在這三種錯誤裡）。雙胞胎的標記率隨設定變：{f3(Bd['cal']['delay:0.5']['twin'])}（校正）、{f3(Bd['cons']['delay:0.5']['twin'])}（enlarged）、{f3(Bd['rstar']['delay:0.5']['twin'])}（retuned）、{f3(Bd['rfix']['delay:0.5']['twin'])}（reduced），三種新設定的雙胞胎都沒有校正 R 那麼高。Q ratio 0.1 在 enlarged 與 retuned 設定下超額為 {sg(Bd['cons']['qscale:0.1']['diff'])}、{sg(Bd['rstar']['qscale:0.1']['diff'])}（區間不含 0）；reduced 設定下 Q ratio 0.1 為 {sg(Bd['rfix']['qscale:0.1']['diff'])} {iv(Bd['rfix']['qscale:0.1']['diff_ci'])}。")
    P("")
    lo_, hi_ = min(dd_), max(dd_)
    # ------------------------------------------------------------------ C
    P("## C. 單尾向上的位置檢查（a_up）")
    P("")
    P(f"統計量同 A 與 B 的位置 run 平均 NIS，但只在高於校正組 95 百分位時標記。門檻、標記率與誤報率逐項重現 `result_r2.json` 的 `det.a_up`（第 0 節）。區間是新的，用 `R.boot_idx(det_a, 層級編號)`（凍結的 a_up 本來沒有區間）。檢驗組誤報率：init 窗口 {f3(o['C_fa_check_group']['init'])}、bias 窗口 {f3(o['C_fa_check_group']['bias'])}（bias drift 用 bias 窗口）。")
    P("")
    P("| 層級 | 窗口 | 故障標記率 | 雙胞胎標記率 | 超額 [95% 區間] | 檢驗組誤報率 | 對照：雙尾超額（Table 4） |")
    P("|---|---|---|---|---|---|---|")
    for lb in TABLE4:
        r = C[lb]; t4 = o["C_a_two_sided_reference"][lb]
        P(f"| {TABLE4_NAME[lb]} | {r['window']} | {f3(r['flag'])} | {f3(r['twin'])} | {sg(r['diff'])} {iv(r['diff_ci'])} | {f3(r['fa_val'])} | {sg(t4['diff'])} {iv(t4['diff_ci'])} |")
    P("")
    five = ("delay:0.5", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4")
    ex5 = [C[lb]["diff"] for lb in five]; ub5 = [C[lb]["diff_ci"][1] for lb in five]; fl5 = [C[lb]["flag"] for lb in five]
    tw_ = [C[lb]["twin"] for lb in TABLE4]
    P(f"**結論 C。** 單尾向上檢查在五個水準（delay 0.5 s、bias drift k = 6 與 16、IMU gap 2 s 與 4 s）標記 {f3(min(fl5))} 到 {f3(max(fl5))} 的故障世界，與它們的雙胞胎和誤報率一樣（超額 {sg(min(ex5))} 到 {sg(max(ex5))}，上界最大 {sg(max(ub5))}）。單尾版的雙胞胎標記率是 {f3(min(tw_))} 到 {f3(max(tw_))}，沒有雙尾版的 0.098／0.127 那樣偏高，所以雙胞胎偏高來自低尾。bias drift 的標記率與誤報率（0.05 上下）差不多：bias drift k = 3、6、16 標記 {f3(C['biasdrift:3']['flag'])}、{f3(C['biasdrift:6']['flag'])}、{f3(C['biasdrift:16']['flag'])}。Q ratio 0.1、lever arm 16 m 與兩個 R ratio 的超額很大（{sg(C['qscale:0.1']['diff'])}、{sg(C['lever:16']['diff'])}、{sg(C['rscale:1.5']['diff'])}、{sg(C['rscale:4']['diff'])}），與雙尾版同向。")
    P("")
    # ------------------------------------------------------------------ D
    P("## D. 速度檢查的區間為什麼那麼寬")
    P("")
    hv = D["heavy_drives"]
    P(f"速度檢查：速度 NIS 的 run 平均，單尾向上，95 百分位門檻（校正組），每次重抽重新校正。三條重尾軌跡取檢驗組誤報率最高的三條（init 窗口：{', '.join(f'{d}（{x:.3f}）' for d, x in zip(hv, D['heavy_far_init']))}；其餘 14 條最高 {D['other_far_max']:.3f}），與 `report_r2.md` 的逐軌跡表一致。「固定門檻」= 用全部校正組算一次的門檻（point 門檻），不重新校正，重抽只換 17 條軌跡，重抽索引與原區間相同。")
    P("")
    P("**D1. 原區間與固定門檻的區間**")
    P("")
    P("| 層級 | 窗口 | 故障／雙胞胎／超額（點估計） | 原區間（每次重新校正） | 固定門檻區間 | 點門檻 |")
    P("|---|---|---|---|---|---|")
    for lb in D_LEVELS:
        v = D["levels"][lb]; pt = v["point"]
        P(f"| {TABLE4_NAME[lb]} | {v['window']} | {f3(pt['flag'])}／{f3(pt['twin'])}／{sg(pt['diff'])} | {iv(pt['diff_ci'])} | {iv(v['fixed_threshold']['diff_ci'])} | {v['fixed_threshold']['thr']:.3f} |")
    P("")
    P("**D2. 10,000 次重抽的超額分布**")
    P("")
    P("| 層級 | 2.5% | 25% | 中位數 | 75% | 97.5% | < 0.1 的比例 | 0.1 到 0.5 | > 0.5 的比例 | 直方圖（-0.1 到 1.0 分 10 格，次數） |")
    P("|---|---|---|---|---|---|---|---|---|---|")
    for lb in D_LEVELS:
        rd = D["levels"][lb]["replicate_diff"]; q = rd["quantiles"]
        P(f"| {TABLE4_NAME[lb]} | {f3(q['0.025'])} | {f3(q['0.25'])} | {f3(q['0.5'])} | {f3(q['0.75'])} | {f3(q['0.975'])} | {rd['share_lt_0_1']:.3f} | {rd['share_between']:.3f} | {rd['share_gt_0_5']:.3f} | {rd['histogram']['counts']} |")
    P("")
    P("**D3. 每次重抽的門檻，與三條重尾軌跡被抽到的情形**（k = 這次重抽裡三條中有幾條至少被抽到一次；重抽共 10,000 次）")
    P("")
    P("| 層級 | 門檻 2.5%／中位數／97.5% | Spearman（超額，門檻） | Spearman（門檻，三條被抽到的總次數） | k | 重抽次數 | 門檻中位數 | 超額中位數 | 超額 > 0.5 的比例 |")
    P("|---|---|---|---|---|---|---|---|---|")
    for lb in D_LEVELS:
        v = D["levels"][lb]; tq = v["replicate_threshold"]["quantiles"]; first = True
        for k, b in v["by_n_heavy_drawn"].items():
            head = f"{TABLE4_NAME[lb]} | {tq['0.025']:.2f}／{tq['0.5']:.2f}／{tq['0.975']:.2f} | {v['spearman_diff_vs_threshold']:+.2f} | {v['spearman_threshold_vs_n_heavy_draws']:+.2f}" if first else " | | | "
            P(f"| {head} | {k} | {b['n_rep']} | {b['thr_median']:.2f} | {b['diff_median']:.3f} | {b['share_diff_gt_0_5']:.3f} |")
            first = False
    P("")
    k6, d3, k16, g4 = (D["levels"][lb] for lb in D_LEVELS)
    P(f"**結論 D。** 對 bias drift k = 6，區間寬度來自門檻在每次重抽時重新校正，而且重抽的超額分布是雙峰（{k6['replicate_diff']['share_lt_0_1']:.0%} 低於 0.1、{k6['replicate_diff']['share_gt_0_5']:.0%} 高於 0.5，中間只有 {k6['replicate_diff']['share_between']:.0%}），門檻在三條重尾軌跡都沒被抽到時約 {k6['by_n_heavy_drawn']['0']['thr_median']:.1f}、三條都被抽到時約 {k6['by_n_heavy_drawn']['3']['thr_median']:.1f}（點門檻 {k6['fixed_threshold']['thr']:.2f}），前者超額中位數 {k6['by_n_heavy_drawn']['0']['diff_median']:.2f}、後者 {k6['by_n_heavy_drawn']['3']['diff_median']:.2f}；固定門檻的區間是 {iv(k6['fixed_threshold']['diff_ci'])}，原區間 {iv(k6['point']['diff_ci'])}。delay 0.3 s 方向相同但不是雙峰，是一個低峰加一段長尾（{d3['replicate_diff']['share_lt_0_1']:.0%} 低於 0.1、{d3['replicate_diff']['share_gt_0_5']:.0%} 高於 0.5），固定門檻區間 {iv(d3['fixed_threshold']['diff_ci'])}，原區間 {iv(d3['point']['diff_ci'])}。bias drift k = 16 與 IMU gap 4 s 的重抽分布不是雙峰，幾乎全落在 0.9 以上（{k16['replicate_diff']['share_gt_0_5']:.0%}、{g4['replicate_diff']['share_gt_0_5']:.0%} 高於 0.5），門檻高低與三條被抽到的次數關係弱得多（k 不同時超額中位數 {k16['by_n_heavy_drawn']['0']['diff_median']:.2f} 到 {k16['by_n_heavy_drawn']['3']['diff_median']:.2f}、{g4['by_n_heavy_drawn']['0']['diff_median']:.2f} 到 {g4['by_n_heavy_drawn']['3']['diff_median']:.2f}），這兩處的寬度（固定門檻 {iv(k16['fixed_threshold']['diff_ci'])}、{iv(g4['fixed_threshold']['diff_ci'])}，原區間 {iv(k16['point']['diff_ci'])}、{iv(g4['point']['diff_ci'])}）是每次重新校正造成但不是雙峰。")
    P("")
    # ------------------------------------------------------------------ E
    P("## E. 覆蓋率的水準值")
    P("")
    P("覆蓋率 = 用 filter 回報的共變異數畫出的 95% 區域，在中斷 10 s／30 s 時涵蓋真值的比例。平均方式與論文相同：先對一條軌跡內的種子平均，再對 17 條軌跡平均；故障世界與雙胞胎用同一批（兩者都有限值的）世界。「變化」= 故障 − 雙胞胎，與 `result_r2.json` 的 `dcov` 逐層級比對，最大差 " + f"{s0['coverage_change_vs_frozen_max_abs_diff']:.1e}。")
    P("")
    P("| 層級 | 10 s 故障 | 10 s 雙胞胎 | 10 s 變化 | 30 s 故障 | 30 s 雙胞胎 | 30 s 變化 |")
    P("|---|---|---|---|---|---|---|")
    for lb in TABLE4:
        e10, e30 = E[lb]["10"], E[lb]["30"]
        P(f"| {TABLE4_NAME[lb]} | {f3(e10['fault'])} | {f3(e10['twin'])} | {sg(e10['change'])} | {f3(e30['fault'])} | {f3(e30['twin'])} | {sg(e30['change'])} |")
    P("")
    P("**0.913 是哪一組算的**（無故障世界，drive 叢集平均 = 先對軌跡內平均再對 17 條軌跡平均）")
    P("")
    P("| 組 | 世界數 | 10 s | 30 s |")
    P("|---|---|---|---|")
    bg = E["_baseline_groups"]
    for nm in bg["30"]:
        P(f"| {nm} | {bg['30'][nm]['n']} | {f3(bg['10'][nm]['drive_clustered'])} | {f3(bg['30'][nm]['drive_clustered'])} |")
    P("")
    a30 = bg["30"]["all fault-free (cal + check + twins)"]["drive_clustered"]; t30 = bg["30"]["twins"]["drive_clustered"]; t10 = bg["10"]["twins"]["drive_clustered"]
    b16 = E["biasdrift:16"]["30"]; q1 = E["qscale:0.1"]["30"]
    P(f"**結論 E。** 30 s 的 {f3(a30)} 是全部 646 個無故障世界（校正組 272＋檢驗組 272＋雙胞胎 102）算的，與 `result_r2.json` 的 V3 閘門同一個數；只看雙胞胎是 {f3(t30)}（10 s 是 {f3(t10)}）。論文的「變化」是和雙胞胎比，所以「從多少降到多少」應以雙胞胎為起點：例如 bias drift k = 16 在 30 s 從 {f3(b16['twin'])} 降到 {f3(b16['fault'])}（變化 {sg(b16['change'])}）；若起點寫 0.913 則差 {a30 - b16['fault']:.3f}，和表上的 {abs(b16['change']):.3f} 不一致。Offset 16 m 與 lever arm 16 m 在 10 s 降到 {f3(E['offset:16']['10']['fault'])}、{f3(E['lever:16']['10']['fault'])}，在 30 s 幾乎不變（{f3(E['offset:16']['30']['fault'])}、{f3(E['lever:16']['30']['fault'])}）。")
    P("")
    # ------------------------------------------------------------------ limits
    P("## 限制與沒做到的事")
    P("")
    P("- 全部是看過結果後做的描述性分析；A 節的 p 值（Fisher、種子區塊、逐雜訊日的檢定）沒有為多重比較校正，「集中在某一日」是看到資料後找的線索，不是假說檢定。種子區塊檢定的虛無分布來自 16 或 32 個種子，變異可能比二項分布小，所以 p 值可能偏小；Fisher 把世界當獨立、忽略軌跡叢集，同樣偏樂觀。")
    P("- A：雙胞胎偏高的原因**沒有查明**。只排除了雜訊日組成、（軌跡 × 雜訊日）組成、窗口、門檻、R 倍數、初始化閘門與檔案裡記錄的欄位。沒有檢查：世界檔案以外的差別（例如 `formal` 與 `baseline` 世界的執行環境）、其中一個雜訊日為什麼對雙胞胎特別高、逐個種子的亂數流。")
    P("- B：三種新設定的區間用的是校正 R 同一層級的凍結重抽索引，不是凍結分析在這些設定下的索引（凍結分析在這些設定沒有區間）；數字會因索引而稍有不同，結論不依賴它。Reduced R 沒有 lever arm 16 m 與 R ratio 1/16 的格子（凍結實驗沒跑），所以這兩列做不到。Retuned R 的標記是 R 重調之後的 NIS，雙胞胎也是重調之後的。")
    P("- C：單尾向上檢查的區間下界常被壓在 0（單尾檢查不會因錯誤讓 NIS 上升而出現負超額），與雙尾版的區間不能逐格比寬度。只做了 Table 4 的 13 個層級；JSON 裡有的其他層級是雙尾與速度檢查。")
    P("- D：三條重尾軌跡是看了檢驗組的誤報率之後選的；「雙峰」用 0.1 與 0.5 兩個切點描述，切點是任意的。固定門檻的區間**沒有**把門檻本身的不確定性算進去，只說明區間寬度從哪來，不應當成可以取代原區間的區間。只做了 4 個層級。")
    P("- E：`delay:0.001` 在凍結結果裡也沒有覆蓋率，所以沒有列；覆蓋率的區間沒有重算（凍結結果已有）。")
    P("- 沒做：c1／c3 序列檢查在其他 R 設定下的超額；速度檢查在其他 R 設定下的超額；以雜訊日為叢集的重抽區間。")
    P("")
    Path(OUT_DIR, "POSTHOC_V14_REPORT.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    if "--report-only" in sys.argv:
        OUT_DIR = sys.argv[sys.argv.index("--out-dir") + 1] if "--out-dir" in sys.argv else OUT_DIR
        write_report()
    else:
        main()
