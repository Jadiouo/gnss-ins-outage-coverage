#!/usr/bin/env python
"""EXPLORATORY / post hoc -- not part of C2 §12 preregistration.  Summary of the four supplementary analyses -> runs/c2_supp_20261030/supp.md (aggregates only).
Reads runs/c2_formal_20261025/merged (read-only) and runs/c2_supp_20261030/out/results_{repro,gap,det,irr}.jsonl."""
import json, os, sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import c2_supp_lib as L
from coast import c2
from coast import c2_analysis as an

ROOT = L.ROOT
FORM = ROOT / "runs/c2_formal_20261025"; SUP = ROOT / "runs/c2_supp_20261030"; OUT = SUP / "out"
SEEDS_R = (1000, 1001, 1002)


def rd(name):
    p = OUT / f"results_{name}.jsonl"
    return [json.loads(l) for l in open(p) if l.strip()] if p.exists() else []


def ci(dm):
    dm = np.asarray(dm, float)
    return float(np.mean(dm)), *an.cluster_boot_ci(dm)


def f3(m):
    return f"{m[0]:+.3f} [{m[1]:+.3f}, {m[2]:+.3f}]"


def drive_means(by):
    return np.array([np.mean(v) for _, v in sorted(by.items())])


def cov_of(c, T):
    return c["cov"].get(str(T), np.nan)


def paired_cov(cells, label, base_label="base", T=30, seeds=SEEDS_R):
    """drive -> mean over seeds of cov_T(label) - cov_T(base) (same drive+seed, setting cal)."""
    b = {(c["drive"], c["seed"]): c for c in cells if c["label"] == base_label and not c.get("failed")}
    by = defaultdict(list)
    for c in cells:
        if c["label"] == label and not c.get("failed") and c["seed"] in seeds and (c["drive"], c["seed"]) in b:
            d = cov_of(c, T) - cov_of(b[(c["drive"], c["seed"])], T)
            if np.isfinite(d):
                by[c["drive"]].append(d)
    return by


def main():
    P = an.read_jsonl([FORM / "merged/results_formal.jsonl"]); B = an.read_jsonl([FORM / "merged/results_base.jsonl"])
    P = an.restrict(P, an.accepted_worlds(P)); B = an.restrict(B, an.accepted_worlds(B))
    okc = lambda cs: [c for c in cs if not c.get("failed")]
    Pcal = [c for c in okc(P) if c["setting"] == "cal"]
    pool = okc(B) + [c for c in okc(P) if c["label"] == "base"]
    pthr = {w: an.calibrate_pairs(pool, "cal", win=w) for w in ("init", "bias")}
    M = ["EXPLORATORY / post hoc — not part of C2 §12 preregistration", "",
         "# C2 supplementary exploratory analyses (2026-10-30)", "",
         "Seen-after-the-fact analyses answering four likely reviewer questions. No p-values, no change to F1/F2. Source: runs/c2_formal_20261025/merged (read-only) and re-runs in "
         "runs/c2_supp_20261030/out (scripts/c2_supp.py, c2_supp_lib.py, c2_supp_analyze.py). Cluster = drive (17), 95% drive-cluster bootstrap CI. Reduced scale is stated per item. "
         "Inferences are marked 【推論】.", ""]

    M += ["## Summary (details and scale below)", "",
          "1. NIS invisibility of gaps does not depend on the resampler: paired NIS power is 0 for gap 0.5-4 s under binned and integral, on regular (1a) and irregular (1b) IMU; dNIS <= +0.04. "
          "The coverage loss also persists with the integral resampler (1b, T=30: gap:4 -0.45 binned vs -0.47 integral; gap:2 -0.18 vs -0.20). With the 200 Hz regular IMU (1a) the integral resampler "
          "gives a larger loss (gap:4 -0.57 vs -0.44), which 1b shows to be an end-sample-noise effect of 200 Hz data, not a binning artefact.",
          "2. Other detectors see more than NIS only where the fault changes the innovations or the bias estimate strongly: the 30-s window max beats NIS mean on lever (0.69 vs 0.55 at 16 m), "
          "bias-estimate drift detects biasdrift:16 (1.00) but not k=3/6 (0.02/0.04); offset, delay, gap, qscale:0.3 stay undetectable by every detector. Innovation lag-1 autocorrelation helps little.",
          "3. Within-donor thresholds are 2-3x tighter (half-width 0.26-0.60 vs pooled 0.87) and raise power for the detectable cells (lever:4 0.01 -> 0.45, lever:16 0.54 -> 0.90, colorR, rscale:0.5); "
          "the biasdrift / gap / offset / delay / yaw90 cells stay at 0.",
          "4. Irregular stamps with ARW-level gyro noise: binned vs integral differ by only +0.007 coverage at T=30 and 0 in NIS; the bin artefact is visible in the gyro angle error (about 5x larger) "
          "but ~20x smaller than the 0.021 rad of the real Uncal data. The C3 magnitude is NOT reproduced by this synthetic IMU (direction only).", "",
          "Compute: local CPU only (16-core shared machine under load ~30), 4 workers, cap 12 GB per part; about 120 core-minutes of filter runs in total (wall ~1 h); no Kaggle.", ""]

    # ------------------------------------------------------------------------------------------ reproduction check
    rep = rd("repro")
    M += ["## 0. Reproduction check (re-run pipeline vs stored formal results)", ""]
    if rep:
        fb = {(c["drive"], c["seed"]): c for c in Pcal if c["label"] == "base"}
        dif = [abs(c["stats"]["nis_mean"] - fb[(c["drive"], c["seed"])]["stats"]["nis_mean"]) for c in rep if (c["drive"], c["seed"]) in fb]
        dcv = [abs(cov_of(c, T) - cov_of(fb[(c["drive"], c["seed"])], T)) for c in rep if (c["drive"], c["seed"]) in fb for T in (10, 30, 60)]
        M.append(f"Baseline cal, binned, regular IMU, {len(dif)} worlds (drive x seed 1000/1001): max |NIS mean difference| = {max(dif):.2e}; max |coverage difference| (T=10/30/60) = {max(dcv):.2e}. "
                 "The wrappers (`prepare_ex`, `run_filter_ex`) reproduce `c2.prepare` / `c2.run_filter` numerically.")
    else:
        M.append("not run")
    M.append("")

    # ------------------------------------------------------------------------------------------ item 1
    gap = rd("gap")
    M += ["## 1. gap cells with integral-preserving resampling (resamp.resample_integral, gyro) instead of ekf.resample bins", ""]
    if gap:
        nd = len({c["drive"] for c in gap}); ws = len({(c["drive"], c["seed"]) for c in gap if c["label"] == "base"})
        M += [f"Scale: {nd} drives x seeds {SEEDS_R} = {ws} worlds (formal had 6 seeds; the binned side below is restricted to the same worlds, taken from the stored formal results). "
              "Switch: `c2_supp_lib.prepare_ex(resampler='integral')`; ekf.resample / inject.py untouched. Caution: the synthetic IMU here is regular 200 Hz white-noise samples; the integral resampler bridges a gap from the two raw END samples, so the integral column also carries an "
              "end-sample-noise effect that a real 50 Hz sensor would not have. Read 1b (irregular, real-rate IMU, both resamplers re-run) for the resampler question.", "",
              "Delta = coverage(gap) - coverage(same-world baseline under the same resampler); drive-mean [95% CI]. Power = paired NIS two-sided detection power at the formal pooled seed-pair thresholds (5% FA), drive mean.", "",
              "| cell | resampler | dCov T=10 | dCov T=30 | dCov T=60 | dNIS | paired NIS power |", "|---|---|---|---|---|---|---|"]
        thr = pthr["init"]
        rows = {}
        for lb in ("gap:0.5", "gap:1", "gap:2", "gap:4"):
            for rs, cells in (("binned (formal, same worlds)", Pcal), ("integral", gap)):
                tt = []
                for T in (10, 30, 60):
                    tt.append(f3(ci(drive_means(paired_cov(cells, lb, T=T)))))
                # NIS
                if rs == "integral":
                    gcal = [dict(c, setting="cal", rv=1.0) for c in gap if not c.get("failed")]
                    dn = an.paired_stat_deltas(gcal, lb, "cal", "nis", "init")
                else:
                    dn = an.paired_stat_deltas([c for c in Pcal if c["seed"] in SEEDS_R], lb, "cal", "nis", "init")
                dnv = [x for v in dn.values() for x in v]
                pw = np.mean([np.mean([an.reject(x, thr["nis"], "two") for x in v]) for v in dn.values() if v])
                M.append(f"| {lb} | {rs} | {tt[0]} | {tt[1]} | {tt[2]} | {np.mean(dnv):+.3f} | {an.fmt_power(float(pw))} |")
                rows[(lb, rs)] = drive_means(paired_cov(cells, lb, T=30))
        M += ["", "Baseline (no fault) absolute coverage, same worlds:", "", "| resampler | T=10 | T=30 | T=60 | NIS mean |", "|---|---|---|---|---|"]
        for rs, cells in (("binned (formal)", [c for c in Pcal if c["label"] == "base" and c["seed"] in SEEDS_R]), ("integral", [c for c in gap if c["label"] == "base"])):
            byd = {T: defaultdict(list) for T in (10, 30, 60)}; nn = defaultdict(list)
            for c in cells:
                for T in (10, 30, 60):
                    byd[T][c["drive"]].append(cov_of(c, T))
                nn[c["drive"]].append(c["stats"]["nis_mean"])
            M.append(f"| {rs} | " + " | ".join(f"{np.mean(drive_means(byd[T])):.3f}" for T in (10, 30, 60)) + f" | {np.mean(drive_means(nn)):.2f} |")
        # paired difference integral - binned in dCov30 (drive-wise)
        M += ["", "Resampler effect on the gap loss (dCov T=30 integral minus binned, same drives; negative = integral loses more):", ""]
        for lb in ("gap:0.5", "gap:1", "gap:2", "gap:4"):
            bi = paired_cov(Pcal, lb, T=30); ii = paired_cov(gap, lb, T=30)
            ds = sorted(set(bi) & set(ii))
            M.append(f"- {lb}: {f3(ci([np.mean(ii[d]) - np.mean(bi[d]) for d in ds]))}")
        # dgap profile for gap:4
        try:
            M += ["", "gap:4, dCov T=30 by time since the last gap (dgap, s), paired by fork time; pooled forks over drives/seeds:", "",
                  "| dgap bin (s) | binned n | binned dCov30 | integral n | integral dCov30 |", "|---|---|---|---|---|"]
            acc = {"b": defaultdict(lambda: [0, 0.0]), "i": defaultdict(lambda: [0, 0.0])}
            for tag, cells, root in (("b", [c for c in Pcal if c["label"] == "gap:4" and c["seed"] in SEEDS_R], FORM / "merged"), ("i", [c for c in gap if c["label"] == "gap:4"], OUT)):
                bcells = {(c["drive"], c["seed"]): c for c in (Pcal if tag == "b" else gap) if c["label"] == "base"}
                for c in cells:
                    bc = bcells.get((c["drive"], c["seed"]))
                    if bc is None:
                        continue
                    cols, fa = an.load_forks(root, c); _, ba = an.load_forks(root, bc)
                    for lo, hi, n, d in an.gap_profile(fa, ba, cols, 30):
                        if n:
                            acc[tag][(lo, hi)][0] += n; acc[tag][(lo, hi)][1] += d * n
            for k in sorted(set(acc["b"]) | set(acc["i"])):
                nb, sb = acc["b"][k]; ni, si = acc["i"][k]
                M.append(f"| {k[0]:g}-{k[1]:g} | {nb} | {sb/max(nb,1):+.3f} | {ni} | {si/max(ni,1):+.3f} |")
        except Exception as e:
            M.append(f"(gap-distance profile failed: {e})")
        M.append("")
    else:
        M += ["not run", ""]


    # ---- item 1b: gap cells on the irregular-stamp IMU, binned vs integral (apples-to-apples)
    gi = [c for c in rd("gapirr") if not c.get("failed")]
    if gi:
        thr = pthr["init"]
        M += ["### 1b. Same, on the irregular-stamp synthetic IMU (gyro 19/20 ms, accel 16/17 ms): binned vs integral, both re-run", "",
              f"Scale: {len({c['drive'] for c in gi})} drives x seeds {sorted({c['seed'] for c in gi})}. Reason for 1b: in 1a the regular synthetic IMU is 200 Hz white-noise samples; the integral resampler "
              "bridges a gap with the mean rate between the two raw END samples (single 200 Hz samples, noise sd 0.021 rad/s), the binned one with the 4-sample bin averages (0.011 rad/s). "
              "A real 50 Hz sensor has no such averaging advantage, so 1a mixes a resampler effect with a sample-noise effect; 1b gives both resamplers an IMU of real rate.", "",
              "| cell | resampler | dCov T=10 | dCov T=30 | dCov T=60 | dNIS | paired NIS power |", "|---|---|---|---|---|---|---|"]
        for lb in ("gap:0.5", "gap:1", "gap:2", "gap:4"):
            for rs in ("bin", "integral"):
                cells = [dict(c, rv=1.0) for c in gi if c["resampler"] == rs]
                tt = [f3(ci(drive_means(paired_cov(cells, lb, T=T)))) for T in (10, 30, 60)]
                dn = an.paired_stat_deltas(cells, lb, "cal", "nis", "init"); dnv = [x for v in dn.values() for x in v]
                pw = np.mean([np.mean([an.reject(x, thr["nis"], "two") for x in v]) for v in dn.values() if v])
                M.append(f"| {lb} | {rs} | {tt[0]} | {tt[1]} | {tt[2]} | {np.mean(dnv):+.3f} | {an.fmt_power(float(pw))} |")
        M += ["", "Resampler effect on the gap loss, irregular IMU (dCov T=30 integral minus binned, drive-paired; negative = integral loses more):", ""]
        for lb in ("gap:0.5", "gap:1", "gap:2", "gap:4"):
            bi = paired_cov([c for c in gi if c["resampler"] == "bin"], lb, T=30); ii = paired_cov([c for c in gi if c["resampler"] == "integral"], lb, T=30)
            ds = sorted(set(bi) & set(ii)); M.append(f"- {lb}: {f3(ci([np.mean(ii[d]) - np.mean(bi[d]) for d in ds]))}")
        M.append("")

    # ------------------------------------------------------------------------------------------ item 2
    det = rd("det")
    M += ["## 2. Other detectors (paired, seed-pair thresholds at 5% FA, as in §12.4)", ""]
    DETS = ["nis_mean", "w30max", "bias_chi2", "bias_drift", "ac1"]
    NAMES = {"nis_mean": "NIS mean (ref)", "w30max": "30-s window max of mean NIS", "bias_chi2": "bias states + P: mean b'P_b^-1 b", "bias_drift": "bias-estimate 60-s change / (q*sqrt60)", "ac1": "lag-1 autocorr of standardised innovation"}
    M += ["What the stored C2 outputs contain: per cell only whole-run NIS mean / median, along-track mean, corr(NIS, speed) and the per-fork outage records -- **no innovation series, "
          "no bias-state or P history**. So windowed NIS, bias-state tests and innovation autocorrelation = **需重跑** (missing: per-update NIS / innovation / bias estimate / P_b). "
          "They were re-run here with `run_filter_ex`, which records those series (same arithmetic as c2.run_filter, item 0).", ""]
    if det:
        base = [c for c in det if c["label"] == "base" and not c.get("failed")]
        seeds_b = sorted({c["seed"] for c in base}); fl = [c for c in det if c["label"] != "base" and not c.get("failed")]
        M += [f"Scale: baseline seeds {seeds_b} ({len(seeds_b)} per drive -> {len(seeds_b)*(len(seeds_b)-1)} ordered seed pairs per drive for thresholds); fault cells on seeds "
              f"{sorted({c['seed'] for c in fl})}, 13 cells (lever 8/16, offset 16, biasdrift 3/6/16, gap 4, rscale 4, colorR 5, qscale 0.3, delay 0.5, yaw90, transpose), R=cal, gate on. "
              "Binned resampler, regular synthetic IMU (as C2). Thresholds are recomputed on this re-run's own baselines (also for NIS, so the NIS column is comparable and differs slightly from the formal 12-seed numbers).", ""]

        def thr_for(win):
            res = {}
            for d in DETS:
                by = defaultdict(dict)
                for c in base:
                    x = c["det"][win][d]
                    if np.isfinite(x):
                        by[c["drive"]][c["seed"]] = x
                diffs = [m[a] - m[b] for m in by.values() for a in m for b in m if a != b]
                res[d] = L.pair_thr(diffs)
            return res
        TH = {w: thr_for(w) for w in ("init", "bias")}
        M += ["Thresholds (two-sided half-widths hi; paired Delta units):", "", "| window | " + " | ".join(DETS) + " |", "|---|" + "---|" * len(DETS)]
        for w in ("init", "bias"):
            M.append(f"| {w} | " + " | ".join(f"{TH[w][d]['hi']:.3g}" for d in DETS) + " |")
        bmap = {(c["drive"], c["seed"]): c for c in base}
        labels = sorted({c["label"] for c in fl}, key=lambda s: (s.split(":")[0], float(s.split(":")[1])))
        mode_of = {"w30max": "up"}
        M += ["", "Paired detection power (drive mean over seeds), two-sided unless noted; entries 0 = undetectable at this threshold, not 'no effect'. w30max is also shown one-sided up.", "",
              "| cell | win | " + " | ".join(NAMES[d] for d in DETS) + " | w30max (up) |", "|---|---|" + "---|" * (len(DETS) + 1)]
        summary = {}
        for lb in labels:
            cls = lb.split(":")[0]; win = an.eff_window(cls); cs = [c for c in fl if c["label"] == lb]
            row = []
            for d in DETS + ["w30max_up"]:
                dd, mode = (d, "two") if d != "w30max_up" else ("w30max", "up")
                by = defaultdict(list)
                for c in cs:
                    b = bmap.get((c["drive"], c["seed"]))
                    if b is None:
                        continue
                    x, y = c["det"][win][dd], b["det"][win][dd]
                    if np.isfinite(x) and np.isfinite(y):
                        by[c["drive"]].append(float(L.rejects(x - y, TH[win][dd], mode)))
                p = float(np.mean([np.mean(v) for v in by.values()])) if by else float("nan")
                row.append(p); summary[(lb, d)] = p
            M.append(f"| {lb} | {win} | " + " | ".join(an.fmt_power(p) if np.isfinite(p) else "n/a" for p in row) + " |")
        # mean paired deltas
        M += ["", "Mean paired Delta (fault - same-world baseline) of each statistic, drive mean:", "", "| cell | " + " | ".join(DETS) + " |", "|---|" + "---|" * len(DETS)]
        for lb in labels:
            cls = lb.split(":")[0]; win = an.eff_window(cls); cs = [c for c in fl if c["label"] == lb]; r = []
            for d in DETS:
                by = defaultdict(list)
                for c in cs:
                    b = bmap.get((c["drive"], c["seed"]))
                    if b is not None and np.isfinite(c["det"][win][d]) and np.isfinite(b["det"][win][d]):
                        by[c["drive"]].append(c["det"][win][d] - b["det"][win][d])
                r.append(float(np.mean([np.mean(v) for v in by.values()])) if by else float("nan"))
            M.append(f"| {lb} | " + " | ".join(f"{x:+.3g}" for x in r) + " |")
        M += ["", "Baseline level of each statistic (drive-mean of fault-free runs): " + "; ".join(f"{d} = {np.mean([c['det']['init'][d] for c in base if np.isfinite(c['det']['init'][d])]):.3g}" for d in DETS), ""]
    else:
        M += ["not run", ""]

    # ------------------------------------------------------------------------------------------ item 3
    M += ["## 3. Thresholds within donor date instead of pooled over donors", ""]
    runs_w = {w: [(c["drive"], c["donor"], an.stat(c, "nis", w)) for c in pool if c["setting"] == "cal" and c["label"] == "base"] for w in ("init", "bias")}
    ndon = len({r[1] for r in runs_w["init"]})
    M += [f"Full formal scale (no re-run): {len(runs_w['init'])} fault-free cal runs ({len({r[0] for r in runs_w['init']})} drives x 12 seeds), {ndon} donor dates. "
          "In a formal world the fault cell and its baseline share the donor, so the true paired null does not contain donor-to-donor spread, but the pooled seed-pair thresholds (§12.4) "
          "difference runs that have DIFFERENT donors (donor = date[(crc32(drive)+seed) mod n], so within a drive two seeds share a donor only when they differ by a multiple of n). "
          "Definition used here (my choice, 【推論】 of what 'within donor' should mean): centre each run's NIS mean on its drive mean, then for each donor take all ordered pairs of different runs "
          "with that donor (across drives) -> that donor's 5% thresholds; a fault cell is judged against the thresholds of its own donor. Control 'pooled-centred' = same centring, "
          "all pairs regardless of donor (separates the effect of centring from the effect of donor splitting). Caveat 【推論】: runs of the same donor resample the same few residual series, so "
          "their noise is more alike than across donors; within-donor spread is therefore smaller by construction, and the true same-world null is exactly 0, so both pooled and within-donor "
          "thresholds are conservative -- the within-donor ones less so.", ""]
    res3 = {}
    for w in ("init", "bias"):
        dd = L.within_donor_pair_diffs(runs_w[w]); allv = np.concatenate(list(dd.values()))
        # pooled-centred: pairs over all runs
        by_drv = defaultdict(list)
        for d, _, x in runs_w[w]:
            if np.isfinite(x):
                by_drv[d].append(x)
        mu = {d: np.mean(v) for d, v in by_drv.items()}
        xc = np.array([x - mu[d] for d, _, x in runs_w[w] if np.isfinite(x)])
        pc = (xc[:, None] - xc[None, :])[~np.eye(len(xc), dtype=bool)]
        res3[w] = dict(donor={k: L.pair_thr(v) for k, v in dd.items()}, pooled_c=L.pair_thr(pc), pooled=pthr[w]["nis"], pairs={k: len(v) for k, v in dd.items()})
    M += ["Threshold half-width hi (two-sided 2.5% tail) of the paired NIS statistic, window init:", "",
          f"- registered pooled (within-drive seed pairs): {res3['init']['pooled']['hi']:.3f} (sd {res3['init']['pooled']['sd']:.3f})",
          f"- pooled-centred control: {res3['init']['pooled_c']['hi']:.3f} (sd {res3['init']['pooled_c']['sd']:.3f})",
          "- within donor: " + ", ".join(f"{k} {v['hi']:.3f}" for k, v in sorted(res3['init']['donor'].items())), ""]
    sdv = [v["sd"] for v in res3["init"]["donor"].values()]
    M.append(f"Within-donor pair sd: median {np.median(sdv):.3f}, range {min(sdv):.3f}-{max(sdv):.3f} (pooled {res3['init']['pooled']['sd']:.3f}).")
    M += ["", "Paired NIS two-sided detection power (drive mean over 6 seeds), registered pooled threshold vs pooled-centred control vs own-donor threshold:", "",
          "| cell | pooled (registered) | pooled-centred | within donor | change (donor - pooled) |", "|---|---|---|---|---|"]
    labs = sorted({c["label"] for c in Pcal if c["label"] != "base"}, key=lambda s: (s.split(":")[0], float(s.split(":")[1])))
    base_by = {(c["drive"], c["seed"]): c for c in Pcal if c["label"] == "base"}
    chg = []; powers = {}
    for lb in labs:
        cls = lb.split(":")[0]; w = an.eff_window(cls)
        r_g, r_c, r_d = defaultdict(list), defaultdict(list), defaultdict(list)
        for c in Pcal:
            if c["label"] != lb:
                continue
            b = base_by.get((c["drive"], c["seed"]))
            if b is None:
                continue
            x, y = an.stat(c, "nis", w), an.stat(b, "nis", w)
            if not (np.isfinite(x) and np.isfinite(y)):
                continue
            dlt = x - y; t_d = res3[w]["donor"].get(c["donor"])
            r_g[c["drive"]].append(float(an.reject(dlt, pthr[w]["nis"], "two")))
            r_c[c["drive"]].append(float(L.rejects(dlt, res3[w]["pooled_c"], "two")))
            if t_d is not None:
                r_d[c["drive"]].append(float(L.rejects(dlt, t_d, "two")))
        g, cc, dn = (float(np.mean([np.mean(v) for v in r.values()])) for r in (r_g, r_c, r_d))
        powers[lb] = (g, cc, dn); chg.append(dn - g)
        M.append(f"| {lb} | {an.fmt_power(g)} | {an.fmt_power(cc)} | {an.fmt_power(dn)} | {dn-g:+.3f} |")
    chg = np.array(chg)
    zero_g = [lb for lb, v in powers.items() if v[0] == 0]; still0 = [lb for lb in zero_g if powers[lb][2] == 0]
    M += ["", f"Summary: {len(labs)} cells; change in power (donor - pooled): median {np.median(chg):+.3f}, max {chg.max():+.3f} ({labs[int(chg.argmax())]}), min {chg.min():+.3f}; "
          f"cells with change > +0.05: {int((chg > 0.05).sum())}. Cells with pooled power exactly 0: {len(zero_g)}; of those still 0 within donor: {len(still0)}.", ""]

    # ------------------------------------------------------------------------------------------ item 4
    irr = rd("irr")
    M += ["## 4. Synthetic IMU with irregular stamps: binned vs integral resampling, fault-free baseline", ""]
    if irr:
        ok = [c for c in irr if not c.get("failed")]
        nd = len({c["drive"] for c in ok}); sds = sorted({c["seed"] for c in ok})
        g = [c["stamp"]["gyro"] for c in ok if "stamp" in c]; a_ = [c["stamp"]["acc"] for c in ok if "stamp" in c]
        M += [f"Scale: {nd} drives x seeds {sds}; same worlds as the formal regular-IMU baseline (same truth, noise, 200 Hz signal), only the sampling differs. Irregular stamps (`irregular_stamps`, "
              f"`irregularize`): gyro dt in {{19, 20}} ms i.i.d. with P(19)=0.725 (mean rate {np.mean([x[0] for x in g]):.1f} Hz; empty 50-Hz bins {np.mean([x[1] for x in g]):.3f}, 2+ sample bins "
              f"{np.mean([x[2] for x in g]):.3f}; real Pixel4 2022 Uncal per imu_rate table: 51.9 Hz, 0.006 / 0.043), accel dt in {{16, 17}} ms ({np.mean([x[0] for x in a_]):.1f} Hz). Each stamped "
              "sample is the mean rate over the cell between neighbouring stamp midpoints, so the raw samples integrate to the true angle exactly. Fault-free, R=cal, gate on, forks every 60 s.", "",
              "| IMU / resampler | cov T=10 | cov T=30 | cov T=60 | NIS mean | 2D-NEES>bound share T=30 |", "|---|---|---|---|---|---|"]
        reg = [c for c in Pcal if c["label"] == "base" and c["seed"] in sds]
        rows = {}
        for name, cells in (("regular 200 Hz IMU, binned (formal, same worlds)", reg), ("irregular, binned (ekf.resample)", [c for c in ok if c["resampler"] == "bin"]),
                            ("irregular, integral (resample_integral)", [c for c in ok if c["resampler"] == "integral"])):
            byd = {T: defaultdict(list) for T in (10, 30, 60)}; nn = defaultdict(list)
            for c in cells:
                for T in (10, 30, 60):
                    byd[T][c["drive"]].append(cov_of(c, T))
                nn[c["drive"]].append(c["stats"]["nis_mean"])
            m = {T: ci(drive_means(byd[T])) for T in (10, 30, 60)}; rows[name] = (byd, nn)
            M.append(f"| {name} | " + " | ".join(f"{m[T][0]:.3f} [{m[T][1]:.3f},{m[T][2]:.3f}]" for T in (10, 30, 60)) + f" | {np.mean(drive_means(nn)):.2f} | {1-m[30][0]:.3f} |")
        M += ["", "Paired differences of drive means (same drives):", ""]
        names = list(rows)
        for (i, j) in ((1, 0), (2, 0), (2, 1)):
            for T in (10, 30):
                ds = sorted(set(rows[names[i]][0][T]) & set(rows[names[j]][0][T]))
                m = ci([np.mean(rows[names[i]][0][T][d]) - np.mean(rows[names[j]][0][T][d]) for d in ds])
                M.append(f"- cov T={T}: {names[i]} minus {names[j]}: {f3(m)}")
            ds = sorted(set(rows[names[i]][1]) & set(rows[names[j]][1]))
            m = ci([np.mean(rows[names[i]][1][d]) - np.mean(rows[names[j]][1][d]) for d in ds])
            M.append(f"- NIS mean: {names[i]} minus {names[j]}: {f3(m)}")
        M.append("")

        # direct angle check (analogue of the C3 angle_check): 30-s gyro-angle increment error of each resampler vs the fine-signal angle, one world per drive (seed 1000)
        try:
            os.environ.setdefault("COAST_RAW", str(ROOT / "data/gsdc2020"))
            pool_n = c2.load_noise_pool(str(SUP / "assets")); rc = c2.load_R(str(SUP / "assets/R_table.csv")); toff = json.load(open(SUP / "toff.json"))
            eb, ei = [], []
            for drv in c2.list_drives():
                w = c2.make_world(drv, c2.pick_phone(drv), 1000, pool=pool_n, rcal=rc, tend=1500.0, noise="boot", t_off=toff[drv])
                tf = w.G0[:, 0] / 1e3; Thf = np.cumsum(w.G0[:, 1:4], 0) / 200.0
                L.make_irregular(w, 1000)
                for rs, acc in (("bin", eb), ("integral", ei)):
                    tc, _, Gr = L.do_resample(w.A0, w.G0, 50.0, rs)
                    Th = np.cumsum(Gr, 0) / 50.0; ref = np.c_[[np.interp(tc + 0.01, tf, Thf[:, j]) for j in range(3)]].T
                    e = Th - ref; n30 = 30 * 50; inc = e[n30::n30] - e[:-n30:n30]
                    acc.append(float(np.sqrt(np.mean(inc ** 2))))
            M += ["", f"Direct check, gyro angle error over 30 s windows (RMS over axes/windows, rad; seed 1000, {len(eb)} drives, vs fine-signal angle): binned {np.mean(eb):.2e} (range "
                  f"{min(eb):.1e}-{max(eb):.1e}), integral {np.mean(ei):.2e}. C3 diagnosis on the REAL Uncal gyro (PROGRESS, angle_check): ~0.021 rad per 30 s, against the filter's "
                  "assumed 0.014 rad. 【推論】 The synthetic gyro noise is white at exactly the filter's qg, so mis-weighting of double/empty bins adds little here; the real-data artefact "
                  "is therefore larger than what stamp irregularity alone produces with ARW-level noise (the real gyro has more high-frequency content than the filter's white model)."]
        except Exception as e:
            M.append(f"(angle check failed: {e})")
    else:
        M += ["not run", ""]

    (SUP / "supp.md").write_text("\n".join(M) + "\n")
    print("\n".join(M))


if __name__ == "__main__":
    main()
