#!/usr/bin/env python
"""POST HOC analysis (descriptive).  Written AFTER the Run 2 results (runs/r2_formal_20261128/report_r2.md, result_r2.json) were known; not part of the frozen R2 design
(research/phase3/stage6/R2_DESIGN.md).  No frozen file is modified; frozen code is only imported (read-only): file readers (scripts/r2_analyze.py: world_stems, world_problems,
load_world) and the analysis functions of src/coast/r2_analysis.py (RunIndex, quantile_thresholds, unpaired_eval, boot_idx, count_matrix, weighted_quantiles, seq_cal_params,
seq_run_stats).

Question: for the detectors that the frozen analysis already has, what is the EXCESS flag rate  flag-rate(fault run) - flag-rate(same-world fault-free twin run)?
Detectors, thresholds and windows are exactly the frozen ones (R2_DESIGN s4.1, s4.3, s4.5; scripts/r2_analyze.py UNPAIRED / section_seq_detectors):
  a        unpaired run-mean position NIS, two-sided 2.5 % / 97.5 % of the calibration group (seeds 3009-3024)
  du       unpaired run-mean speed NIS, one-sided 95th percentile of the calibration group
  c1       position-NIS CUSUM (up), kappa = 0.02 sigma0, mu0 / sigma0 pooled over the calibration group, run maximum vs 95th percentile of the calibration group
  c3(N)    position-NIS sliding-window mean maximum, N = 60 (main), also 30 and 300, 95th percentile of the calibration group
Windows as in the frozen analysis: 'bias' for biasdrift:*, 'init' for everything else (incl. biasdrift_late).  Twin = base@cal of the same (drive, seed), same window.
Step 1 (verification): rebuild the flag rate of every level with the frozen function R.unpaired_eval and compare with result_r2.json (thresholds, false-alarm rate, power, interval).
Step 2: excess = per world flag(fault) - flag(twin) (worlds where both statistics are finite), within-drive mean, then mean over the 17 drives (the frozen 'power' convention).
Intervals: drive-cluster bootstrap (17 drives, B = 10,000), the SAME resample indices as the frozen analysis for the same detector and level (R.boot_idx(hyp no., level no.): hyp = det_a for a,
det_d for du, seq for c1 / c3, the level no. of R.LEVEL_NO); thresholds are re-calibrated on every resample (as in the frozen R.boot_power); fault and twin are flagged with the same
replicate thresholds; percentile 95 % interval.  Seed = R.BOOT_SEED = 20261127.
Run (from the published per-run summaries; no per-update series needed):
    python -I scripts/r2_posthoc_excess.py [--summaries data/exp2_run_summaries.csv.gz] [--frozen-result results/exp2/result_r2.json] [--out-dir results/recomputed/posthoc_20261128]
Run (author only, from the per-world output of the simulation, which is not released; this is how the shipped files were made):
    python -I scripts/r2_posthoc_excess.py --worlds <output directory of scripts/r2_run.py> --out-dir <directory>
"""
import argparse, importlib.util, json, sys, time, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
from coast import r2_analysis as R
from coast import summaries as S

RUN_DIR = None                       # set by main(): the per-world output directory (author only)
OUT_DIR = "results/recomputed/posthoc_20261128"
FROZEN_RESULT = "results/exp2/result_r2.json"
SUMMARIES = "data/exp2_run_summaries.csv.gz"
B_BOOT = R.BOOT_B
# name -> (getter name, mode, alpha, hyp key, key of frozen json: (section, key))
DETS = {
    "a":      ("nis", "two", 0.05, "det_a", ("det", "a")),
    "du":     ("nisv", "up", 0.05, "det_d", ("det", "du")),
    "c1":     ("det:c1|0.02|pos", "up", 0.05, "seq", ("seq", "c1|0.02|pos")),
    "c3_60":  ("det:c3|60|pos", "up", 0.05, "seq", ("seq", "c3|60|pos")),
    "c3_30":  ("det:c3|30|pos", "up", 0.05, "seq", ("seq", "c3|30|pos")),
    "c3_300": ("det:c3|300|pos", "up", 0.05, "seq", ("seq", "c3|300|pos")),
}
BOOT_FROZEN = ("a", "du")              # the frozen analysis has bootstrap intervals for these at every level


def load_frozen_reader():
    spec = importlib.util.spec_from_file_location("r2_analyze_frozen", ROOT / "scripts" / "r2_analyze.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def read_worlds(fz, stems, log, keep_seq):
    out = []
    for i, stem in enumerate(stems):
        done = fz.world_done(RUN_DIR, stem); prob = fz.world_problems(RUN_DIR, stem, done, True)
        if prob:
            raise SystemExit(f"world {stem} incomplete: {prob}")
        for r in fz.load_world(RUN_DIR, stem, keep_seq_settings=("cal",), keep_forks_settings=()):
            if r["setting"] != "cal":
                continue
            r.pop("v2", None); r.pop("fork", None); r.pop("mech", None)
            if not keep_seq:
                r.pop("seq", None)
            out.append(r)
        if (i + 1) % 100 == 0:
            log(f"  read {i + 1}/{len(stems)} worlds")
    return out


def fill_det(runs, params):
    """frozen section fill_seq, restricted to what is needed: r['det'][win] = R.seq_run_stats(seq, win, params[win], None) (date reference irrelevant for c1 / c3)."""
    for r in runs:
        if r.get("seq") is None or r.get("failed"):
            continue
        r["det"] = {win: R.seq_run_stats(r["seq"], win, params[win], None) for win in ("init", "bias")}


def drive_rate(F, d, M, nD):
    A = np.zeros((nD, len(d))); A[d, np.arange(len(d))] = 1.0
    cnt = A.sum(1); has = (cnt > 0).astype(float); A = A / np.where(cnt > 0, cnt, 1)[:, None]
    P = A @ F.astype(float)
    Mf = M.T.astype(float); den = (Mf * has[:, None]).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (Mf * P).sum(0) / np.where(den > 0, den, 1), np.nan)


def pct_ci(rep):
    rep = np.asarray(rep, float); rep = rep[np.isfinite(rep)]
    return [float(np.quantile(rep, 0.025)), float(np.quantile(rep, 0.975))] if len(rep) else [float("nan")] * 2


def main():
    global RUN_DIR, OUT_DIR, FROZEN_RESULT, SUMMARIES
    ap = argparse.ArgumentParser()
    ap.add_argument("--summaries", default=SUMMARIES); ap.add_argument("--worlds", default=None); ap.add_argument("--frozen-result", default=FROZEN_RESULT); ap.add_argument("--out-dir", default=OUT_DIR)
    a = ap.parse_args(); RUN_DIR, OUT_DIR, FROZEN_RESULT, SUMMARIES = a.worlds, a.out_dir, a.frozen_result, a.summaries
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    logf = open(Path(OUT_DIR) / "excess_run_log.txt", "a")
    def log(s):
        line = f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')}  {s}"; print(line, flush=True); logf.write(line + "\n"); logf.flush()
    frozen = json.load(open(FROZEN_RESULT if Path(FROZEN_RESULT).is_absolute() else ROOT / FROZEN_RESULT))
    if RUN_DIR:                                   # author only: per-world output with the per-update series
        fz = load_frozen_reader()
        stems = fz.world_stems(RUN_DIR); seed_of = lambda s: int(s.rsplit("_s", 1)[1])
        st_cal = [s for s in stems if seed_of(s) in R.CAL_SEEDS]; st_rest = [s for s in stems if seed_of(s) not in R.CAL_SEEDS]
        log(f"START excess; worlds {len(stems)} (calibration {len(st_cal)}, others {len(st_rest)})")
        runs_cal = read_worlds(fz, st_cal, log, keep_seq=True)
        idx_cal = R.RunIndex(runs_cal, cfg=dict(fault=(), cal=R.CAL_SEEDS, val=()))
        cal_seq_runs = [r for r in idx_cal.runs_of("base", "cal", "cal") if r.get("seq") is not None]
        params = {win: R.seq_cal_params([r["seq"] for r in cal_seq_runs], win) for win in ("init", "bias")}
        log(f"calibration runs with series: {len(cal_seq_runs)}; mu0/sigma0 init pos {params['init']['pos']}, bias pos {params['bias']['pos']}")
        fill_det(runs_cal, params)
        for r in runs_cal:
            r.pop("seq", None)
        runs_rest = read_worlds(fz, st_rest, log, keep_seq=True)
        fill_det(runs_rest, params)
        for r in runs_rest:
            r.pop("seq", None)
        runs = runs_cal + runs_rest
    else:                                         # published per-run summaries (the statistics of the sequential checks are in the table)
        runs = [r for r in S.read_runs(SUMMARIES, with_bank=False) if r["setting"] == "cal"]
        log(f"START excess; {len(runs)} runs of the calibrated-R setting from {SUMMARIES}")
    idx = R.RunIndex(runs)
    nD = idx.nD; assert nD == 17
    levels = [lb for lb in R.LEVEL_ORDER if idx.runs_of(lb, "cal", "fault")]
    log(f"levels {len(levels)}, drives {nD}, A3 worlds {len(idx.A3)}")
    out = dict(B=B_BOOT, boot_seed=R.BOOT_SEED, levels=levels, detectors={}, verification={})
    for dk, (name, mode, alpha, hypk, (sec, fkey)) in DETS.items():
        hyp = R.HYP_NO[hypk]; rows = {}; ver = {}
        for lb in levels:
            win = R.window_of(lb); ln = R.LEVEL_NO[lb]
            cal = idx.vec("base", "cal", "cal", name, win); val = idx.vec("base", "cal", "val", name, win); fa = idx.vec(lb, "cal", "fault", name, win)
            Bk = B_BOOT if dk in BOOT_FROZEN else 0
            ev = R.unpaired_eval(cal, val, fa, nD, mode, alpha, hyp=hyp, level_no=ln, B=Bk)           # frozen function, frozen indices
            fj = (frozen.get(sec, {}).get(fkey, {}) or {}).get(lb)
            v = dict(power=ev["power"], fa=ev["fa"], thr=ev["thr"], n=ev["n"], ci=ev.get("ci"), ub95=ev.get("ub95"))
            if fj is not None:
                v.update(frozen_power=fj.get("power"), frozen_fa=fj.get("fa"), frozen_thr=fj.get("thr"), frozen_n=fj.get("n"), frozen_ci=fj.get("ci"), frozen_ub95=fj.get("ub95"))
            ver[lb] = v
            # ----- excess (paired per world)
            g = R.getter(name, win); pairs = []
            for r in idx.runs_of(lb, "cal", "fault"):
                b = idx.rec.get(("base", "cal", r["drive"], r["seed"]))
                if b is None or b.get("failed"):
                    continue
                xf, xb = g(r), g(b)
                if np.isfinite(xf) and np.isfinite(xb):
                    pairs.append((idx.di[r["drive"]], xf, xb))
            d = np.array([p[0] for p in pairs]); xf = np.array([p[1] for p in pairs]); xb = np.array([p[2] for p in pairs])
            thr = R.quantile_thresholds(cal.x, alpha)
            rf, rb = R.rejects(xf, thr, mode).astype(float), R.rejects(xb, thr, mode).astype(float)
            row = dict(window=win, n=len(pairs), n_level=len(fa), flag=R.mean_of_drive_means(R.Vec(d, d, d, rf), nD), twin=R.mean_of_drive_means(R.Vec(d, d, d, rb), nD))
            row["diff"] = row["flag"] - row["twin"]
            M = R.count_matrix(R.boot_idx(hyp, ln, nD, B_BOOT), nD)
            Q = R.weighted_quantiles(cal.x, M[:, cal.d], R._thr_q(mode, alpha)); lo, hi = R._thr_from_q(Q, mode)
            ok = np.isfinite(Q[:, 0])[None, :]
            with np.errstate(invalid="ignore"):
                if mode == "two":
                    jf = ((xf[:, None] < lo[None, :]) | (xf[:, None] > hi[None, :])) & ok; jb = ((xb[:, None] < lo[None, :]) | (xb[:, None] > hi[None, :])) & ok
                else:
                    jf = (xf[:, None] > lo[None, :]) & ok; jb = (xb[:, None] > lo[None, :]) & ok
            row.update(flag_ci=pct_ci(drive_rate(jf, d, M, nD)), twin_ci=pct_ci(drive_rate(jb, d, M, nD)), diff_ci=pct_ci(drive_rate(jf.astype(float) - jb.astype(float), d, M, nD)))
            rows[lb] = row
        # base row (twin = fault-world baselines, window init)
        cal = idx.vec("base", "cal", "cal", name, "init"); basev = idx.vec("base", "cal", "fault", name, "init"); thr = R.quantile_thresholds(cal.x, alpha)
        rows["base"] = dict(window="init", n=len(basev), n_level=len(basev), flag=R.power_point(R.Vec(basev.d, basev.s, basev.g, R.rejects(basev.x, thr, mode).astype(float)), nD))
        rows["base"]["twin"] = rows["base"]["flag"]; rows["base"]["diff"] = 0.0; rows["base"]["flag_ci"] = rows["base"]["twin_ci"] = rows["base"]["diff_ci"] = [float("nan")] * 2
        valv = idx.vec("base", "cal", "val", name, "init"); calv = cal
        out["detectors"][dk] = dict(getter=name, mode=mode, alpha=alpha, rows=rows,
                                    fa_val=dict(init=float(R.rejects(valv.x, thr, mode).mean()), bias=float(R.rejects(idx.vec("base", "cal", "val", name, "bias").x, R.quantile_thresholds(idx.vec("base", "cal", "cal", name, "bias").x, alpha), mode).mean())))
        out["verification"][dk] = ver
        log(f"detector {dk} done")
    # ------------------------------------------------------------------ verification summary
    summ = {}
    for dk, ver in out["verification"].items():
        mx = dict(power=0.0, fa=0.0, thr=0.0, n=0, ci=0.0, ub95=0.0); ncmp = 0; missing = 0
        for lb, v in ver.items():
            if "frozen_power" not in v:
                missing += 1; continue
            ncmp += 1
            mx["power"] = max(mx["power"], abs(v["power"] - v["frozen_power"])); mx["fa"] = max(mx["fa"], abs(v["fa"] - v["frozen_fa"]))
            mx["n"] = max(mx["n"], abs(v["n"] - v["frozen_n"]))
            for k in v["thr"]:
                if v["frozen_thr"].get(k) is not None:
                    mx["thr"] = max(mx["thr"], abs(v["thr"][k] - v["frozen_thr"][k]) / max(abs(v["frozen_thr"][k]), 1e-12))
            if v.get("ci") and v.get("frozen_ci"):
                mx["ci"] = max(mx["ci"], max(abs(a - b) for a, b in zip(v["ci"], v["frozen_ci"]))); mx["ub95"] = max(mx["ub95"], abs(v["ub95"] - v["frozen_ub95"]))
        summ[dk] = dict(n_levels_compared=ncmp, n_levels_missing_in_frozen=missing, **{f"max_abs_diff_{k}": x for k, x in mx.items()})
    out["verification_summary"] = summ
    Path(OUT_DIR, "excess_flags.json").write_text(json.dumps(out, indent=1, default=float))
    # ------------------------------------------------------------------ text tables
    L = ["POST HOC (descriptive). Excess flag rate of the frozen Run 2 detectors: flag rate of the fault runs - flag rate of the same-world fault-free twin runs.",
         f"Rates are drive-clustered (mean over the 17 drives of the within-drive share); 95 % percentile interval of the drive-cluster bootstrap (B = {B_BOOT}, frozen resample indices, seed {R.BOOT_SEED}, thresholds re-calibrated per resample).",
         "Thresholds and windows exactly as in the frozen analysis; only aggregate rows (no per-world rows)."]
    for dk, e in out["detectors"].items():
        L += ["", "=" * 120, f"DETECTOR {dk}  (statistic {e['getter']}, mode {e['mode']}, alpha {e['alpha']});  validation-group false-alarm rate: init {e['fa_val']['init']:.3f}, bias {e['fa_val']['bias']:.3f}",
              f"  {'level':<20}{'win':<6}{'n':>4}{'flag':>8}{'twin':>8}{'diff':>8}   95% interval of diff"]
        for lb, r in e["rows"].items():
            nm = "base (fault worlds)" if lb == "base" else lb
            iv = "" if lb == "base" else f"[{r['diff_ci'][0]:+.3f}, {r['diff_ci'][1]:+.3f}]"
            L.append(f"  {nm:<20}{r['window']:<6}{r['n']:>4}{r['flag']:>8.3f}{r['twin']:>8.3f}{r['diff']:>+8.3f}   {iv}")
    Path(OUT_DIR, "excess_flags.txt").write_text("\n".join(L) + "\n")
    V = ["VERIFICATION: flag rate (= detector power in the frozen analysis) rebuilt here with the frozen R.unpaired_eval vs the shipped result_r2.json.", ""]
    for dk, s in summ.items():
        V.append(f"{dk}: {s}")
    for dk, ver in out["verification"].items():
        V += ["", f"--- {dk}: level, n (mine/frozen), power mine, power frozen, fa mine, fa frozen"]
        for lb, v in ver.items():
            if "frozen_power" in v:
                V.append(f"  {lb:<20}{v['n']:>4}/{v['frozen_n']:<4}{v['power']:>9.4f}{v['frozen_power']:>9.4f}   {v['fa']:.4f} {v['frozen_fa']:.4f}")
    Path(OUT_DIR, "excess_verification.txt").write_text("\n".join(V) + "\n")
    log("DONE excess"); log(json.dumps(summ))


if __name__ == "__main__":
    main()
