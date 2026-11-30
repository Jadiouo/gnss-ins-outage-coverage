#!/usr/bin/env python
"""POST HOC analysis (descriptive).  Written AFTER the Run 2 results (runs/r2_formal_20261128/report_r2.md, result_r2.json) were known.  It is NOT part of the frozen R2 design
(research/phase3/stage6/R2_DESIGN.md) and no frozen file is modified; frozen code is only imported (read-only) for the file readers and the drive-cluster resampling.

Question: how often does a Quartararo-and-Langel-style bank of finite-window cumulative innovation monitors (the "FIND" algorithm) flag a Run 2 run, compared with the same-world
fault-free twin run?

--------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Monitor definition (Quartararo and Langel 2022, "Cumulative Innovations Monitors in Kalman Filters", research/phase3/stage3/contrib/papers/quartararo2022_cumulative_innovations_bank.txt)
  * Sect. 3.2 snapshot monitor: s_k = y_k' S_k^-1 y_k (the NIS), chi-square with m dof under fault-free conditions; threshold T_k = F^-1_{chi2_m}(1 - Pfa)   [Eq. (4)].
  * Sect. 3.3 cumulative monitor: s_k = sum over the last k update epochs of y_i' S_i^-1 y_i   [Eq. (5)], chi-square with m*k dof (innovations uncorrelated in time).
  * Sect. 3.4 FIND bank: the snapshot monitor plus N finite-window cumulative monitors (window lengths are integer multiples of B epochs; the paper's example is N = 60, B = 10 at 1 Hz,
    i.e. 10 s ... 600 s in 10 s steps; Fig. 3 shows N = 4, B = 2).  The bank alarms if ANY monitor exceeds its threshold [Eq. (8): s_FIND = max_i s_i / T_i, threshold 1].
  * Pfa allocation [Eqs. (6)-(7)]: Pfa_i = Pfa_req / (N + 1) for i = 1..N+1 (N cumulative monitors + the snapshot monitor), conservative (Bonferroni) because the monitors are correlated.
    In the paper Pfa is a per-measurement-epoch probability (Sect. 6: Pfa = 1e-5 at 1 Hz = about 0.86 false alarms per day).
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Choices fixed BEFORE any fault cell was read (copied to runs/r2_posthoc_20261128/bank_spec.txt with a time stamp; this script refuses to read a fault world unless that file exists
and its body equals the one regenerated from the constants below):
  Window set     K = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512) accepted updates (1 Hz, so about seconds): the snapshot monitor (k = 1) + N = 9 cumulative monitors (N + 1 = 10 monitors).
                 The paper gives only an example (linear steps of B = 10), so a geometric series 1, 2, 4, ... up to the first power of two that covers 300 s is used (consistent with the
                 frozen sequence statistics N = 30 / 60 / 300).  512 <= the smallest number of accepted updates in a statistics window of any calibration / validation run (872).
  Updates        As in the frozen sequence statistics: only accepted updates (status == 1) with t >= t_stat0 (window 'init') or t >= t_eff0 (window 'bias') enter; updates skipped by the
                 innovation gate (and forced updates) are not in the sequence.  "The last k updates" = the last k accepted updates of the window; the monitor k is evaluated only once k
                 updates of the window exist (never across the window start); the dof of an accepted update is 2 for the position NIS (E, N) and 2 for the speed NIS (E, N), so the dof
                 of monitor k is 2k.
  Thresholds     (T1) theory, paper literal: T_k = chi2.ppf(1 - Pfa_req/(N+1), 2k) per epoch, Pfa_req = nominal (0.05 or 0.10).
                 (T2) theory, run-level Bonferroni over epochs: Pfa_i = nominal / ((N+1) * N_REF), N_REF = 1000 (about the number of accepted updates in a window).
                 (T3) empirical: per-monitor threshold = the same quantile level q of that monitor's run maximum over the calibration group (seeds 3009-3024, base@cal, A3 worlds, numpy
                 linear quantile); q is found by bisection (40 steps on [0.5, 1)) as the smallest q for which the share of calibration runs with any monitor above its threshold is
                 <= nominal.  Calibrated separately per window (init, bias) and per statistic (position NIS, speed NIS).
  Nominal        0.05 and 0.10.
  Flag           A run is flagged iff, inside its statistics window (init for every family except bias drift, which uses bias; biasdrift_late uses init, as in the frozen analysis),
                 at any time any monitor exceeds its threshold.  Equivalent: max over the window of the sliding sum of the last k NIS values exceeds T_k for some k.
  Statistics     Position NIS and speed NIS each get their own bank (the speed one is for comparison).
  Intervals      Drive-cluster bootstrap exactly as the frozen analysis (17 drives resampled with replacement, B = 10,000, numpy default_rng([20261127, 100 + config no., window no.]),
                 R.boot_idx).  The empirical thresholds are RE-CALIBRATED on every resample (calibration drives are the resampled drives); theory thresholds are constants.  The
                 resample is shared by all levels of one (config, window), so intervals of different levels are not independent.  Percentile 95 % intervals (2.5 / 97.5).
  Rates          Drive-clustered like the frozen 'power': share flagged within a drive, then mean over drives.  Excess = flag(fault run) - flag(same-world fault-free twin = base@cal of the
                 same (drive, seed), same window), paired per world, averaged within drive, then over drives.  False-alarm rate on the validation group (seeds 3025-3040) = pooled share,
                 as in the frozen V4.
Run (from the published per-run summaries, which hold the run maxima of every monitor):
    python -I scripts/r2_posthoc_bank.py [--summaries data/exp2_run_summaries.csv.gz] [--out-dir results/recomputed/posthoc_20261128]
Run (author only, from the per-world output of the simulation, which is not released; this is how the shipped files were made):
    python -I scripts/r2_posthoc_bank.py --worlds <output directory of scripts/r2_run.py> --out-dir <directory>
The specification file results/exp2/posthoc_20261128/bank_spec.txt is the one that was written, with its time stamp, before any fault world was read; the script
checks that its body equals the one regenerated from the constants of this file.
"""
import argparse, hashlib, importlib.util, json, sys, time, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
from scipy import stats as st
from coast import r2_analysis as R
from coast import summaries as S

RUN_DIR = None                       # set by main(): the per-world output directory (author only)
OUT_DIR = str(ROOT / "results/recomputed/posthoc_20261128")
SUMMARIES = str(ROOT / "data/exp2_run_summaries.csv.gz")
K_SET = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512)
DOF_PER_UPDATE = 2
NOMINALS = (0.05, 0.10)
YTYPES = ("pos", "vel")
KINDS = ("theory_epoch", "theory_bonf", "empirical")
N_REF = 1000
BISECT_ITERS = 40
Q_LO = 0.5
B_BOOT = R.BOOT_B                      # 10,000
BOOT_HYP0 = 100
WIN_NO = {"init": 0, "bias": 1}
CONFIGS = [(k, nom, yt) for k in KINDS for nom in NOMINALS for yt in YTYPES]     # config no. = position in this list
CFG_KEY = lambda c: f"{c[0]}|nom{c[1]:.2f}|{c[2]}"
SPEC_FILE = ROOT / "results/exp2/posthoc_20261128/bank_spec.txt"


def spec_body():
    return "\n".join([
        "POST HOC SPECIFICATION of the Quartararo-and-Langel style monitor bank (written before any fault cell of Run 2 was read by scripts/r2_posthoc_bank.py)",
        "Method source: Quartararo and Langel 2022, Sect. 3.2-3.4, Eqs. (4)-(8): snapshot monitor + N finite-window cumulative monitors, alarm if any monitor exceeds its threshold,",
        "  Pfa_i = Pfa_req/(N+1) (Eq. 7); thresholds from the inverse chi-square cdf with m*k degrees of freedom (Eq. 4, Eq. 5).",
        f"window lengths K (accepted updates, ~seconds at 1 Hz) = {K_SET}  -> snapshot + N = {len(K_SET) - 1} cumulative monitors, N+1 = {len(K_SET)} monitors",
        "  (geometric series up to the first power of two covering 300 s; the paper only gives a linear example B = 10, N = 60)",
        "sequence = accepted updates (status 1) with t >= t_stat0 (window init) or t >= t_eff0 (window bias); skipped (gated) and forced updates do not enter; monitor k needs k updates inside the window",
        f"dof of monitor k = {DOF_PER_UPDATE} * k (position NIS: E,N; speed NIS: E,N)",
        f"nominal rates = {NOMINALS}",
        "thresholds: (T1) theory_epoch  T_k = chi2.ppf(1 - nominal/(N+1), 2k)  [paper literal, per update epoch]",
        f"            (T2) theory_bonf   T_k = chi2.ppf(1 - nominal/((N+1)*N_REF), 2k), N_REF = {N_REF}  [run-level Bonferroni over epochs]",
        f"            (T3) empirical     same quantile level q for every monitor of the run maxima of the calibration group (seeds 3009-3024, base@cal, A3 worlds, numpy linear),",
        f"                               q = smallest level (bisection {BISECT_ITERS} steps on [{Q_LO}, 1)) whose calibration share of runs with any monitor above threshold <= nominal;",
        "                               per window (init, bias) and per statistic (position NIS, speed NIS) separately",
        "flagged run = at any time inside its statistics window any monitor above its threshold; window per level as in the frozen analysis (bias for biasdrift:*, init otherwise incl. biasdrift_late)",
        "statistics: position NIS bank and speed NIS bank, each with its own thresholds",
        "twin = base@cal of the same (drive, seed) world, same window; excess = flag(fault) - flag(twin), per world, within-drive mean, then mean over the 17 drives",
        "false-alarm rate = pooled share of validation runs (seeds 3025-3040) flagged; also reported on the calibration group",
        f"intervals: drive-cluster bootstrap, B = {B_BOOT}, rng = default_rng([{R.BOOT_SEED}, {BOOT_HYP0} + config no., window no. (init 0, bias 1)]) via coast.r2_analysis.boot_idx,",
        "           empirical thresholds re-calibrated on every resample; percentile 95 % interval; config no. = position in the list of (kind, nominal, statistic):",
        "           " + "; ".join(f"{i}:{CFG_KEY(c)}" for i, c in enumerate(CONFIGS)),
        "rules: window set, thresholds, flag definition and statistics are not changed after seeing fault-cell results; a technical error is reported with the original result kept.",
    ])


def write_or_check_spec():
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    body = spec_body(); sha = hashlib.sha256(body.encode()).hexdigest()
    if not SPEC_FILE.exists():
        ts = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
        SPEC_FILE.write_text(f"# written at {ts}\n# sha256 of the body below: {sha}\n{body}\n")
        return ts, sha, True
    txt = SPEC_FILE.read_text().split("\n")
    if "\n".join(txt[2:]).rstrip("\n") != body:
        raise SystemExit("bank_spec.txt differs from the constants of this script: refuse to continue (pre-registered choices must not change)")
    return txt[0].replace("# written at ", ""), sha, False


# ----------------------------------------------------------------------------------------------------------------------------------- reading
def load_frozen_reader():
    spec = importlib.util.spec_from_file_location("r2_analyze_frozen", ROOT / "scripts" / "r2_analyze.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def run_max(y):
    """Maximum over the window of the sliding sum of the last k values, for k in K_SET (NaN if fewer than k values)."""
    y = np.asarray(y, float)
    c = np.concatenate([[0.0], np.cumsum(y)])
    return np.array([float((c[k:] - c[:-k]).max()) if len(y) >= k else np.nan for k in K_SET])


def read_worlds(fz, stems, log):
    """Run records of the 'cal' setting of the given worlds (streamed one world at a time; only compact run-maxima are kept)."""
    out = []
    for i, stem in enumerate(stems):
        done = fz.world_done(RUN_DIR, stem); prob = fz.world_problems(RUN_DIR, stem, done, True)
        if prob:
            raise SystemExit(f"world {stem} incomplete: {prob}")
        for r in fz.load_world(RUN_DIR, stem, keep_seq_settings=("cal",), keep_forks_settings=()):
            if r["setting"] != "cal":
                continue
            rec = dict(drive=r["drive"], seed=r["seed"], label=r["label"], setting="cal", donor=r.get("donor"), rv=r.get("rv"), failed=r["failed"], accepted=r["accepted"])
            if not r["failed"] and r.get("seq") is not None:
                bank = {}
                for win in ("init", "bias"):
                    w = R.seq_window(r["seq"], win)
                    bank[win] = dict(pos=run_max(w["y_pos"]), vel=run_max(w["y_vel"]), n=int(len(w["y_pos"])))
                rec["bank"] = bank
            out.append(rec)
        if (i + 1) % 100 == 0:
            log(f"  read {i + 1}/{len(stems)} worlds")
    return out


# ----------------------------------------------------------------------------------------------------------------------------------- thresholds
def theory_thresholds(kind, nominal):
    if kind == "theory_epoch":
        p = nominal / len(K_SET)
    else:
        p = nominal / (len(K_SET) * N_REF)
    return np.array([st.chi2.ppf(1 - p, DOF_PER_UPDATE * k) for k in K_SET])


def flags_any(M, thr):
    """M (m, K) run maxima, thr (Bn, K) -> (m, Bn) bool: any monitor above its threshold (NaN never alarms)."""
    out = np.zeros((M.shape[0], thr.shape[0]), bool)
    with np.errstate(invalid="ignore"):
        for j in range(M.shape[1]):
            out |= M[:, j][:, None] > thr[:, j][None, :]
    return out


def empirical_thresholds(Mcal, W, nominal):
    """Common quantile level q for all monitors, per replicate (rows of the integer weight matrix W (Bn, n)); returns (thr (Bn, K), q (Bn,), calibration rate (Bn,))."""
    n, Kn = Mcal.shape; Bn = W.shape[0]
    order = [np.argsort(Mcal[:, j], kind="stable") for j in range(Kn)]
    xs = [Mcal[order[j], j] for j in range(Kn)]
    cums = [np.cumsum(W[:, order[j]], axis=1, dtype=np.int32) for j in range(Kn)]
    N = cums[0][:, -1].astype(float)

    def thr_at(q):
        h = (N - 1) * q; k0 = np.floor(h).astype(np.int64); frac = h - k0; k1 = np.minimum(k0 + 1, N.astype(np.int64) - 1)
        thr = np.empty((Bn, Kn))
        for j in range(Kn):
            i0 = np.minimum((cums[j] <= k0[:, None]).sum(1), n - 1); i1 = np.minimum((cums[j] <= k1[:, None]).sum(1), n - 1)
            thr[:, j] = xs[j][i0] + frac * (xs[j][i1] - xs[j][i0])
        return thr

    def rate(thr):
        return (W * flags_any(Mcal, thr).T).sum(1) / N

    lo = np.full(Bn, Q_LO); hi = np.full(Bn, 1.0)
    for _ in range(BISECT_ITERS):
        mid = 0.5 * (lo + hi); ok = rate(thr_at(mid)) <= nominal
        hi = np.where(ok, mid, hi); lo = np.where(ok, lo, mid)
    thr = thr_at(hi)
    return thr, hi, rate(thr)


def drive_rate(F, d, Mcnt, nD):
    """F (m, Bn) in {0,1}, d (m,) drive indices, Mcnt (Bn, nD) drive multiplicities -> (Bn,) mean over resampled drives of the within-drive mean (drives without runs left out)."""
    A = np.zeros((nD, len(d))); A[d, np.arange(len(d))] = 1.0
    cnt = A.sum(1); has = (cnt > 0).astype(float); A = A / np.where(cnt > 0, cnt, 1)[:, None]
    P = A @ F.astype(float)                                       # (nD, Bn)
    Mf = Mcnt.T.astype(float)
    den = (Mf * has[:, None]).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (Mf * P).sum(0) / np.where(den > 0, den, 1), np.nan)


def pooled_rate(F, d, Mcnt, nD):
    n_d = np.bincount(d, minlength=nD).astype(float)
    c_d = np.array([F[d == k].sum(0) for k in range(nD)], float)   # (nD, Bn)
    Mf = Mcnt.T.astype(float)
    return (Mf * c_d).sum(0) / (Mf * n_d[:, None]).sum(0)


def ci(rep):
    rep = np.asarray(rep, float); rep = rep[np.isfinite(rep)]
    return [float(np.quantile(rep, 0.025)), float(np.quantile(rep, 0.975))] if len(rep) else [float("nan")] * 2


def main():
    global RUN_DIR, OUT_DIR, SUMMARIES
    ap = argparse.ArgumentParser(); ap.add_argument("--spec-only", action="store_true")
    ap.add_argument("--summaries", default=SUMMARIES); ap.add_argument("--worlds", default=None); ap.add_argument("--out-dir", default=OUT_DIR)
    args = ap.parse_args(); RUN_DIR, OUT_DIR, SUMMARIES = args.worlds, args.out_dir, args.summaries
    ts, sha, created = write_or_check_spec()
    print(f"spec {'written' if created else 'verified'}: {SPEC_FILE} ({ts}) sha256(body)={sha}")
    if args.spec_only:
        return
    logf = open(Path(OUT_DIR) / "bank_run_log.txt", "a")
    def log(s):
        line = f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')}  {s}"; print(line, flush=True); logf.write(line + "\n"); logf.flush()
    log(f"START bank; spec time stamp {ts}; spec sha256 {sha}; spec file mtime {datetime.datetime.fromtimestamp(SPEC_FILE.stat().st_mtime).astimezone().isoformat(timespec='seconds')}")
    if RUN_DIR:                                   # author only: per-world output with the per-update series
        fz = load_frozen_reader()
        stems = fz.world_stems(RUN_DIR); seed_of = lambda s: int(s.rsplit("_s", 1)[1])
        st_cal = [s for s in stems if seed_of(s) in R.CAL_SEEDS]; st_val = [s for s in stems if seed_of(s) in R.VAL_SEEDS]; st_fault = [s for s in stems if seed_of(s) in R.FAULT_SEEDS]
        log(f"worlds: calibration {len(st_cal)}, validation {len(st_val)}, fault {len(st_fault)} (fault worlds are not opened before the thresholds exist)")
        runs_cv = read_worlds(fz, st_cal, log) + read_worlds(fz, st_val, log)
        get_fault = lambda: read_worlds(fz, st_fault, log)
    else:                                         # published per-run summaries
        allruns = [r for r in S.read_runs(SUMMARIES) if r["setting"] == "cal"]
        log(f"{len(allruns)} runs of the calibrated-R setting from {SUMMARIES}")
        runs_cv = [r for r in allruns if r["seed"] in R.CAL_SEEDS or r["seed"] in R.VAL_SEEDS]
        get_fault = lambda: [r for r in allruns if r["seed"] in R.FAULT_SEEDS]
    idx_cv = R.RunIndex(runs_cv, cfg=dict(fault=(), cal=R.CAL_SEEDS, val=R.VAL_SEEDS))
    drives = idx_cv.drives; nD = len(drives); assert nD == 17, nD
    di = idx_cv.di
    cal_runs = [r for r in idx_cv.runs_of("base", "cal", "cal") if "bank" in r]; val_runs = [r for r in idx_cv.runs_of("base", "cal", "val") if "bank" in r]
    log(f"calibration runs {len(cal_runs)}, validation runs {len(val_runs)}")
    res = dict(spec_time=ts, spec_sha256=sha, K=list(K_SET), B=B_BOOT, boot_seed=R.BOOT_SEED, n_cal=len(cal_runs), n_val=len(val_runs), configs={})
    thr_store = {}                       # (cfg no, win) -> (thr (Bn, K) bootstrap, thr point (1, K), Mcnt)
    for ci_no, cfg in enumerate(CONFIGS):
        kind, nom, yt = cfg; key = CFG_KEY(cfg); entry = dict(kind=kind, nominal=nom, stat=yt, hyp=BOOT_HYP0 + ci_no, windows={})
        for win in ("init", "bias"):
            Mc = np.array([r["bank"][win][yt] for r in cal_runs]); dc = np.array([di[r["drive"]] for r in cal_runs])
            Mv = np.array([r["bank"][win][yt] for r in val_runs]); dv = np.array([di[r["drive"]] for r in val_runs])
            Mcnt = R.count_matrix(R.boot_idx(BOOT_HYP0 + ci_no, WIN_NO[win], nD, B_BOOT), nD)
            if kind == "empirical":
                t0 = time.time()
                thr1, q1, rate1 = empirical_thresholds(Mc, np.ones((1, len(Mc)), np.int32), nom)
                thrB, qB, rateB = empirical_thresholds(Mc, Mcnt[:, dc].astype(np.int32), nom)
                log(f"  {key} {win}: empirical thresholds done ({time.time() - t0:.0f}s), point q = {q1[0]:.5f}, calibration rate {rate1[0]:.4f}")
            else:
                thr1 = theory_thresholds(kind, nom)[None, :]; thrB = np.repeat(thr1, B_BOOT, axis=0); q1 = rate1 = None
            Fc = flags_any(Mc, thr1)[:, 0]; Fv = flags_any(Mv, thr1)[:, 0]
            FvB = flags_any(Mv, thrB)
            valB = pooled_rate(FvB, dv, Mcnt, nD)
            FcB = flags_any(Mc, thrB); calB = pooled_rate(FcB, dc, Mcnt, nD)
            entry["windows"][win] = dict(thr=[float(x) for x in thr1[0]], q=(None if q1 is None else float(q1[0])), cal_rate=float(Fc.mean()), cal_rate_ci=ci(calB),
                                         val_rate=float(Fv.mean()), val_rate_ci=ci(valB), n_cal=int(len(Mc)), n_val=int(len(Mv)),
                                         n_nan_monitor_cal=int(np.isnan(Mc).sum()), n_nan_monitor_val=int(np.isnan(Mv).sum()))
            thr_store[(ci_no, win)] = (thr1, thrB, Mcnt)
        res["configs"][key] = entry
        log(f"{key}: val FA init {entry['windows']['init']['val_rate']:.3f} bias {entry['windows']['bias']['val_rate']:.3f}")
    # ------------------------------------------------------------------ fault worlds: spec must exist and be unchanged
    assert SPEC_FILE.exists()
    log(f"FIRST FAULT-WORLD READ now; spec sha256 {hashlib.sha256(spec_body().encode()).hexdigest()} (file time stamp {ts})")
    runs_f = get_fault()
    idx = R.RunIndex(runs_cv + runs_f)                                # registered groups
    levels = [lb for lb in R.LEVEL_ORDER if idx.runs_of(lb, "cal", "fault")]
    log(f"levels with runs: {len(levels)}")
    rows = {k: {} for k in res["configs"]}
    base_runs = [r for r in idx.runs_of("base", "cal", "fault") if "bank" in r]
    for ci_no, cfg in enumerate(CONFIGS):
        kind, nom, yt = cfg; key = CFG_KEY(cfg)
        for lb in ["base"] + levels:
            win = R.window_of(lb) if lb != "base" else "init"
            thr1, thrB, Mcnt = thr_store[(ci_no, win)]
            frs = [r for r in idx.runs_of(lb, "cal", "fault") if "bank" in r]
            pairs = []
            for r in frs:
                b = idx.rec.get(("base", "cal", r["drive"], r["seed"]))
                if b is not None and not b.get("failed") and "bank" in b:
                    pairs.append((r, b))
            d = np.array([di[r["drive"]] for r, _ in pairs])
            Mf = np.array([r["bank"][win][yt] for r, _ in pairs]); Mb = np.array([b["bank"][win][yt] for _, b in pairs])
            Ff1, Fb1 = flags_any(Mf, thr1)[:, 0].astype(float), flags_any(Mb, thr1)[:, 0].astype(float)
            FfB, FbB = flags_any(Mf, thrB), flags_any(Mb, thrB)
            one = np.ones((1, nD), np.int32)
            row = dict(window=win, n=len(pairs), n_runs_level=len(frs), n_failed=idx.n_failed(lb, "cal", "fault"),
                       n_nan_monitor=int(np.isnan(Mf).sum()), flag=float(R.mean_of_drive_means(R.Vec(d, d, d, Ff1), nD)), twin=float(R.mean_of_drive_means(R.Vec(d, d, d, Fb1), nD)))
            row["diff"] = row["flag"] - row["twin"]
            rf = drive_rate(FfB, d, Mcnt, nD); rb = drive_rate(FbB, d, Mcnt, nD); rd = drive_rate(FfB.astype(float) - FbB.astype(float), d, Mcnt, nD)
            # sensitivity added after the first run (does not change any registered quantity): same drive resamples, thresholds FIXED at the full-calibration values
            rdf = drive_rate(np.repeat((Ff1 - Fb1)[:, None], Mcnt.shape[0], axis=1), d, Mcnt, nD)
            row.update(flag_ci=ci(rf), twin_ci=ci(rb), diff_ci=ci(rd), diff_ci_fixed_thr=ci(rdf))
            rows[key][lb] = row
        log(f"{key}: levels done")
    for key in rows:
        res["configs"][key]["levels"] = rows[key]
    # ------------------------------------------------------------------ outputs
    Path(OUT_DIR, "bank_flags.json").write_text(json.dumps(res, indent=1))
    L = []
    L.append("POST HOC (descriptive). Monitor bank of Quartararo and Langel 2022 style; window set K = " + str(K_SET) + "; spec time stamp " + ts)
    L.append("Rates are drive-clustered (mean over the 17 drives of the within-drive share); diff = fault flag rate - same-world fault-free twin flag rate; interval = 95 % percentile of the drive-cluster")
    L.append(f"bootstrap (B = {B_BOOT}, seed {R.BOOT_SEED}); empirical thresholds re-calibrated on each resample.  Only aggregate rows (no per-world rows).")
    for key, e in res["configs"].items():
        L.append(""); L.append("=" * 150)
        L.append(f"CONFIG {key}   (kind {e['kind']}, nominal {e['nominal']:.2f}, statistic {e['stat']} NIS)")
        for win in ("init", "bias"):
            w = e["windows"][win]
            L.append(f"  window {win}: calibration-group flagged share {w['cal_rate']:.3f} (n={w['n_cal']}), validation-group false-alarm rate {w['val_rate']:.3f} [{w['val_rate_ci'][0]:.3f}, {w['val_rate_ci'][1]:.3f}] (n={w['n_val']})"
                     + (f", q={w['q']:.5f}" if w["q"] is not None else "") + f"; thresholds T_k: " + " ".join(f"{x:.4g}" for x in w["thr"]))
        L.append(f"  {'level':<20}{'win':<6}{'n':>4}{'flag':>8}{'twin':>8}{'diff':>8}   95% interval of diff (thresholds re-calibrated) | sensitivity: thresholds fixed")
        for lb, r in e["levels"].items():
            nm = "base (fault worlds)" if lb == "base" else lb
            L.append(f"  {nm:<20}{r['window']:<6}{r['n']:>4}{r['flag']:>8.3f}{r['twin']:>8.3f}{r['diff']:>+8.3f}   [{r['diff_ci'][0]:+.3f}, {r['diff_ci'][1]:+.3f}]  |  [{r['diff_ci_fixed_thr'][0]:+.3f}, {r['diff_ci_fixed_thr'][1]:+.3f}]")
    Path(OUT_DIR, "bank_flags.txt").write_text("\n".join(L) + "\n")
    log("DONE bank")


if __name__ == "__main__":
    main()
