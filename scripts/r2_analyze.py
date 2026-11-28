#!/usr/bin/env python
"""R2 analysis: read one R2 output directory, run the validity gates, then every pre-registered analysis of research/phase3/stage6/R2_DESIGN.md s3-s6, and write
report_r2.md (for people) and result_r2.json (every number and verdict, machine readable).  MECHANICAL: no rule, threshold or list is chosen here; all constants and decision
functions are in src/coast/r2_analysis.py.  Report wording follows the commitments of design s7 (no 'independent replication', 'validation', 'pre-registered' without the
"after run 1 was seen" qualifier, no 'confirmed' for H3 / H5 / P rows, no 'mechanism verified').

  python -I scripts/r2_analyze.py --run-dir runs/r2_formal_20261128 [--out-dir DIR] [--run1-dir runs/c2_formal_20261025/merged] [--nboot 10000]

Layout of this file:  A. file readers (the ONLY place that reads R2 output; the format is assumed from R2_DESIGN s2.4 / s10, see R2_IMPL_NOTES_analysis.md)
                      B. run-1 reader (for the side-by-side columns)   C. analysis driver compute_all()   D. report writer   E. main"""
import argparse, glob, hashlib, json, os, sys, time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np

from coast import c2_analysis as an
from coast import r2_analysis as R


# =============================================================================================== A. file readers (R2 output)
class SchemaError(RuntimeError):
    """The R2 output does not look like the format this analysis was written for (R2_DESIGN s2.4 / s10)."""


def _sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def world_done(run_dir, stem):
    """Parsed <stem>.done or None.  A world exists only if its .done is there (schema s1, s6); .tmp leftovers are never read."""
    p = Path(run_dir) / "worlds" / f"{stem}.done"
    if not p.exists():
        return None
    try:
        return json.load(open(p))
    except (OSError, ValueError):
        return None


def world_stems(run_dir):
    """Sorted '<drive>_s<seed>' stems that have a .jsonl (candidates); completeness is decided by world_problems()."""
    return sorted(Path(p).name[:-len(".jsonl")] for p in glob.glob(str(Path(run_dir) / "worlds" / "*.jsonl")))


def world_problems(run_dir, stem, done, verify=True):
    """Why a world does not count as complete (empty list = complete): no .done, a listed file missing, wrong size, or (verify) wrong sha256 (schema s6: three files present with sizes
    matching .done)."""
    if done is None:
        return ["no .done"]
    out = []
    for fn, meta in (done.get("files") or {}).items():
        p = Path(run_dir) / "worlds" / fn
        if not p.exists():
            out.append(f"{fn} missing"); continue
        if p.stat().st_size != meta.get("bytes"):
            out.append(f"{fn} size {p.stat().st_size} != {meta.get('bytes')}")
        elif verify and meta.get("sha256") and _sha256_file(p) != meta["sha256"]:
            out.append(f"{fn} sha256 differs from .done")
    if not (done.get("files")):
        out.append("no file list in .done")
    return out


def _series_header(rec):
    """Header of one run's series: t_stat0, t_eff0, t_tr0 (-> 't0'), n_epoch are top-level jsonl fields (schema s3)."""
    h = dict(rec.get("series_hdr") or {})
    for k in ("t_stat0", "t_eff0", "n_epoch", "n_epoch_acc", "rho", "gate", "trRp_EN"):
        if k not in h and k in rec:
            h[k] = rec[k]
    if "t0" not in h and "t_tr0" in rec:
        h["t0"] = rec["t_tr0"]
    elif "t0" not in h and "t0" in rec:
        h["t0"] = rec["t0"]
    return h


def read_series(z, key):
    """Arrays of one run from an open series npz: '<key>:t' (float64), ':ci' (int32), ':s' (int8 status), ':x' (n, 32) float32 with the column names in the npz entry 'cols' (schema s5;
    falls back to R.SERIES_COLS)."""
    for suf in ("t", "ci", "s", "x"):
        if f"{key}:{suf}" not in z.files:
            raise SchemaError(f"series entry {key}:{suf} missing")
    cols = [str(c) for c in z["cols"]] if "cols" in z.files else list(R.SERIES_COLS)
    if cols != list(R.SERIES_COLS):
        raise SchemaError(f"series columns {cols} differ from the registered order")
    x = z[f"{key}:x"]
    if x.ndim != 2 or x.shape[1] != len(cols):
        raise SchemaError(f"series {key}:x has shape {x.shape}, expected (n, {len(cols)})")
    ser = {"t": z[f"{key}:t"], "ci": z[f"{key}:ci"], "status": z[f"{key}:s"]}
    for j, c in enumerate(cols):
        ser[c] = x[:, j]
    return ser


def _expand_failed(rec):
    """Schema s2: a label whose prepare failed has ONE line with setting 'all' and failed = true.  It stands for every cell of that label in the world's plan (a failed cell counts as present
    for V0 and is left out of numerators and powers)."""
    kind = "fault" if rec.get("mode") == "formal" else "base"
    sets = sorted(s for (lb, s) in R.expected_cells(kind) if lb == rec["label"])
    return [dict(drive=rec["drive"], seed=int(rec["seed"]), label=rec["label"], setting=s, cls=rec.get("cls"), val=rec.get("val"), donor=rec.get("donor"), rv=None, failed=True, accepted=False)
            for s in (sets or ["cal"])]


def load_world(run_dir, stem, keep_seq_settings=("cal",), keep_forks_settings=("cal",)):
    """All run dicts of one world (<stem>.jsonl + <stem>.series.npz + <stem>.forks.npz).  A run dict carries the c2.cell_record fields plus
    x / mech / seq (features from the series), v2 (self-consistency), fork (cols, array) for the settings asked for."""
    run_dir = Path(run_dir)
    recs = [json.loads(l) for l in open(run_dir / "worlds" / f"{stem}.jsonl") if l.strip()]
    sp, fp = run_dir / "worlds" / f"{stem}.series.npz", run_dir / "worlds" / f"{stem}.forks.npz"
    zs = np.load(sp) if sp.exists() else None
    zf = np.load(fp) if fp.exists() else None
    out = []
    for rec in recs:
        if rec.get("failed"):
            out += _expand_failed(rec); continue
        r = dict(drive=rec["drive"], seed=int(rec["seed"]), label=rec["label"], setting=rec["setting"], cls=rec.get("cls"), val=rec.get("val"), donor=rec.get("donor"),
                 rv=rec.get("rv"), failed=False)
        r["trRp"] = rec.get("trRp_EN")
        if r["trRp"] is not None and abs(r["trRp"] / rec["rv"] - R.TR_RP_EN_CAL) / R.TR_RP_EN_CAL > R.TR_RP_EN_TOL:
            raise SchemaError(f"{stem} {rec['label']}@{rec['setting']}: trRp_EN / rv = {r['trRp'] / rec['rv']!r} differs from the R table value {R.TR_RP_EN_CAL} by more than {R.TR_RP_EN_TOL}")
        r["accepted"] = bool(rec["init"]["accepted"]); r["cov"] = {int(k): v for k, v in rec["cov"].items()}
        r["cov_eff"] = {int(k): v for k, v in (rec.get("cov_eff") or {}).items()}; r["stats_win"] = rec.get("stats_win"); r["nfork"] = rec.get("nfork")
        key = rec.get("series_key") or f"{rec['label']}@{rec['setting']}"
        if zs is not None and f"{key}:t" in zs.files:
            hdr = _series_header(rec)
            for k in ("t_stat0", "t_eff0"):
                if k not in hdr:
                    raise SchemaError(f"{stem} {key}: header lacks {k}")
            ser = read_series(zs, key)
            f = R.series_features(ser, hdr, float(rec["rv"]), keep_seq=rec["setting"] in keep_seq_settings)
            r["x"], r["mech"], r["seq"] = f["x"], f["mech"], f["seq"]
            r["v2"] = R.selfcheck_series(ser, hdr, rec.get("stats_win"), float(rec["rv"]))
        else:
            r["x"] = {w: {} for w in ("init", "bias")}; r["mech"] = {}; r["seq"] = None; r["v2"] = None
            if rec["setting"] == "cal":                  # schema s3: every successful cell has a series; a missing one is a V2 failure, not a silent drop
                r["v2"] = dict(ok=False, missing_series=True, max_rel_nispos_rows=float("nan"), max_rel_nisvel_rows=float("nan"))
        # design 3.2: the run-mean position NIS (and the along / corr statistics of detector b) are the stored stats_win values (float64); the series only feeds V2, the sequence statistics,
        # J, the speed NIS and the mechanism.  A damaged series therefore cannot move any series-free analysis.
        for w in ("init", "bias"):
            sw = (rec.get("stats_win") or {}).get(w) or {}
            r["x"].setdefault(w, {})
            r["x"][w]["nis"] = sw.get("nis_mean", np.nan); r["x"][w]["along"] = sw.get("along_mean", np.nan); r["x"][w]["corr"] = sw.get("corr_nis_speed", np.nan)
        if zf is not None and rec["setting"] in keep_forks_settings and rec.get("fork_key") and rec["fork_key"] in zf.files:
            cols = [str(c) for c in zf["cols"]]; r["fork"] = (cols, np.asarray(zf[rec["fork_key"]], float))
        out.append(r)
    return out


def infer_t0(runs):
    """The reference / monitoring boundaries of X1 need the trajectory start t0 in the filter clock (seq['t0']).  Uses the header value if present; otherwise (per drive) the value
    implied by a biasdrift_late run (t_eff0 = t0 + 860 s).  Runs of drives for which neither exists keep NaN (X1 then excludes them and says so)."""
    per_drive = {}
    for r in runs:
        s = r.get("seq")
        if s is not None and np.isfinite(s.get("t0", np.nan)):
            per_drive.setdefault(r["drive"], s["t0"])
    for r in runs:
        s = r.get("seq")
        if s is not None and r["label"].startswith("biasdrift_late") and r["drive"] not in per_drive:
            per_drive[r["drive"]] = s["t_eff0"] - (R.X1_T_ON + R.X1_RAMP)
    n = 0
    for r in runs:
        s = r.get("seq")
        if s is not None and not np.isfinite(s.get("t0", np.nan)) and r["drive"] in per_drive:
            s["t0"] = per_drive[r["drive"]]; n += 1
    return n


def load_r2(run_dir, log=print, keep_seq_settings=("cal",), keep_forks_settings=("cal",), verify=True):
    """Read every COMPLETE world of an R2 output directory (a world counts only with a .done whose three files match it).  Returns (runs, meta); meta lists the incomplete worlds, the
    error files and the .done records (for V1)."""
    stems = world_stems(run_dir)
    if not stems:
        raise SchemaError(f"no worlds/*.jsonl under {run_dir}")
    runs = []; t = time.time(); incomplete = {}; dones = {}
    for i, st in enumerate(stems):
        done = world_done(run_dir, st); prob = world_problems(run_dir, st, done, verify)
        if prob:
            incomplete[st] = prob; continue
        dones[st] = done
        runs += load_world(run_dir, st, keep_seq_settings, keep_forks_settings)
        if (i + 1) % 50 == 0:
            log(f"  loaded {i + 1}/{len(stems)} worlds ({time.time() - t:.0f}s)")
    n_t0 = infer_t0(runs)
    errs = sorted(Path(p).name for p in glob.glob(str(Path(run_dir) / "errors" / "*.txt")))
    return runs, dict(n_world_files=len(stems), n_complete=len(dones), incomplete=incomplete, error_files=errs, n_t0_inferred=n_t0, dones=dones,
                      schema="research/phase3/stage6/R2_OUTPUT_SCHEMA.md (worlds/*.jsonl, *.series.npz, *.forks.npz, *.done)")


ID_FIELDS = ("manifest_sha", "tend", "pool_digest", "rtable_sha256", "toff_sha256", "python", "numpy", "scipy")      # R2_OUTPUT_SCHEMA s6: identity of the program / environment / inputs of a world


def v1_from_done(meta):
    """V1 as far as the analysis can see it (design 6.1 V1, 13 #22): every complete world was written by the same program and environment.  The identity fields of the .done records
    (ID_FIELDS: manifest sha256, tend, noise-pool digest, R-table and t_off sha256, Python / numpy / scipy versions) must be identical across worlds, and every world's files must match its
    .done (sizes, sha256).  Any difference -> FAIL (the whole of R2 is INVALID).  An empty manifest_sha (smoke, tests) -> NOT_CHECKED.  The freeze and regression checks themselves
    are done by r2_run.py (execution side)."""
    dn = meta.get("dones") or {}
    if not dn:
        return dict(status="NOT_CHECKED", detail="no .done records")
    vals = {k: sorted({str(d.get(k)) for d in dn.values()}) for k in ID_FIELDS}
    problems = []
    missing = [k for k in ID_FIELDS if any(k not in d for d in dn.values())]
    if missing:                                                    # the format promises these fields: a missing identity field is a FAIL, not 'consistent'
        problems.append(f"identity fields missing in some .done records: {missing}")
    if any(len(v) != 1 for v in vals.values()):
        problems.append(f"inconsistent across worlds: { {k: v for k, v in vals.items() if len(v) != 1} }")
    if meta.get("incomplete"):
        problems.append(f"{len(meta['incomplete'])} worlds failed the .done integrity check")
    if problems:
        return dict(status="FAIL", detail="; ".join(problems))
    if not vals["manifest_sha"][0] or vals["manifest_sha"][0] == "None":
        return dict(status="NOT_CHECKED", detail="the .done records carry no manifest sha256 (smoke / test output); versions " + ", ".join(f"{k} {vals[k][0]}" for k in ("python", "numpy", "scipy")))
    return dict(status="PASS", detail=f"{len(dn)} worlds, identical identity fields (manifest sha256 {vals['manifest_sha'][0][:12]}..., python {vals['python'][0]}, numpy {vals['numpy'][0]}, scipy {vals['scipy'][0]}, tend, noise-pool digest, R-table and t_off sha256); file sizes / sha256 match the .done records")


def output_manifest_check(run_dir):
    """V1 (as far as the analysis can see it): R2_OUTPUT_MANIFEST.json, if present, lists sha256 of the output files; verify them.  The freeze / regression checks of V1 are done by
    r2_run.py at start (not repeatable here).  Returns dict(status 'PASS' | 'FAIL' | 'NOT_CHECKED', detail)."""
    mp = Path(run_dir) / "R2_OUTPUT_MANIFEST.json"
    if not mp.exists():
        return dict(status="NOT_CHECKED", detail="R2_OUTPUT_MANIFEST.json not found; freeze / regression attestation is r2_run.py's job")
    man = json.load(open(mp)); files = man.get("files", man)
    bad = []
    for rel, sha in files.items():
        p = Path(run_dir) / rel
        if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != sha:
            bad.append(rel)
    return dict(status="FAIL" if bad else "PASS", detail=f"{len(files)} files listed; mismatching or missing: {bad[:10]}")


# =============================================================================================== B. run-1 reader (side-by-side columns and validation)
RUN1_SEEDS = dict(fault=tuple(range(1000, 1006)), cal=tuple(range(1006, 1012)), val=())


def load_run1(merged_dir, velnis_jsonl=None):
    """Run-1 cells (runs/c2_formal_20261025/merged) in the run-dict format; optional velocity NIS means merged from the c2_velnis results (label x seed x window; R = cal only)."""
    runs = []
    for fn in ("results_formal.jsonl", "results_base.jsonl"):
        with open(Path(merged_dir) / fn) as f:
            for l in f:
                if not l.strip():
                    continue
                c = json.loads(l)
                if c.get("failed"):
                    runs.append(dict(drive=c["drive"], seed=c["seed"], label=c["label"], setting=c["setting"], failed=True)); continue
                sw = c["stats_win"]
                runs.append(dict(drive=c["drive"], seed=c["seed"], label=c["label"], setting=c["setting"], cls=c["cls"], donor=c["donor"], rv=c["rv"], failed=False,
                                 accepted=c["init"]["accepted"], cov={int(k): v for k, v in c["cov"].items()},
                                 x={w: {"nis": sw[w]["nis_mean"], "along": sw[w].get("along_mean", np.nan), "corr": sw[w].get("corr_nis_speed", np.nan)} for w in ("init", "bias")}))
    if velnis_jsonl:
        vel = {}
        with open(velnis_jsonl) as f:
            for l in f:
                if l.strip():
                    c = json.loads(l); vel[(c["drive"], c["seed"], c["label"])] = c["det"]
        for r in runs:
            if r["setting"] == "cal" and not r["failed"] and (r["drive"], r["seed"], r["label"]) in vel:
                d = vel[(r["drive"], r["seed"], r["label"])]
                for w in ("init", "bias"):
                    r["x"][w]["nisv"] = d[w]["nisv_mean"]
    return runs


# =============================================================================================== C. analysis driver
class Ctx:
    """Shared state of one analysis: the run index, the number of bootstrap replicates, cached vectors, a progress logger."""

    def __init__(self, idx, B=R.BOOT_B, log=print):
        self.idx, self.B, self.log = idx, B, log
        self._v, self._p = {}, {}

    @property
    def nD(self):
        return self.idx.nD

    @property
    def nG(self):
        return self.idx.nG

    def vec(self, label, setting, group, name, win):
        k = (label, setting, group if isinstance(group, str) else tuple(group), name, win)
        if k not in self._v:
            self._v[k] = self.idx.vec(label, setting, group, name, win)
        return self._v[k]

    def paired(self, label, setting, group, name, win):
        k = (label, setting, group if isinstance(group, str) else tuple(group), name, win)
        if k not in self._p:
            self._p[k] = self.idx.paired(label, setting, group, name, win)
        return self._p[k]

    def pairs(self, setting, group, name, win):
        """Seed-pair differences of the fault-free runs of a group (the null of the paired detector)."""
        k = ("pairs", setting, group if isinstance(group, str) else tuple(group), name, win)
        if k not in self._v:
            self._v[k] = R.seed_pair_diff_vec(self.vec("base", setting, group, name, win))
        return self._v[k]

    def levels(self, setting="cal", group="fault"):
        return [lb for lb in R.LEVEL_ORDER if self.idx.runs_of(lb, setting, group)]

    def hyp_levels(self, setting):
        """Levels (in LEVEL_ORDER) present in the fault worlds at an R setting, including the failed-init cells (so that counts are not hidden)."""
        return [lb for lb in R.LEVEL_ORDER if any(True for (l, s, d, sd) in self.idx.rec if l == lb and s == setting)]


# ---- sequence statistics per run ----------------------------------------------------------------------------------------
def fill_seq(ctx):
    """[4.3, 4.4] compute every sequence statistic of every cal-setting run that has a stored series: parameters (mu0, sigma0, date references) from the calibration group only."""
    idx = ctx.idx
    cal_runs = [r for r in idx.runs_of("base", "cal", "cal") if r.get("seq") is not None]
    if not cal_runs:
        return dict(done=False, reason="no calibration-group series")
    params, dsum = {}, {}
    for win in ("init", "bias"):
        params[win] = R.seq_cal_params([r["seq"] for r in cal_runs], win)
        dsum[win] = R.seq_date_sums([(idx.gi.get(r["donor"], -1), r["seq"]) for r in cal_runs], win)
    cal_ids = {id(r) for r in cal_runs}
    n = 0; n_no_date = 0
    for r in idx.runs:
        if r.get("seq") is None or r["setting"] != "cal" or r.get("failed"):
            continue
        r["det"] = {}
        for win in ("init", "bias"):
            g = idx.gi.get(r["donor"], -1); S, N = dsum[win].get(g, (np.nan, 0))
            if id(r) in cal_ids:                                                         # leave-one-out for the calibration runs themselves [4.3]
                y = R.seq_window(r["seq"], win)["y_pos"]; S, N = S - float(y.sum()), N - len(y)
            ref = S / N if N > 0 else None
            if ref is None and win == "init":
                n_no_date += 1                                                           # the run's donor date has no calibration-group run: c1-d / c3-d are NaN (excluded)
            r["det"][win] = R.seq_run_stats(r["seq"], win, params[win], ref)
        r["det"]["init"].update(R.x1_run_stats(r["seq"], params["init"]))
        n += 1
    return dict(done=True, n_runs=n, n_no_date_reference=n_no_date, params={w: {k: v for k, v in p.items()} for w, p in params.items()}, n_cal_runs=len(cal_runs))


# ---- effect sizes -------------------------------------------------------------------------------------------------------
def section_effect(ctx, run1=False):
    """[3.2-3.7] d for every level and R setting (cal, cons, rfix: dNIS; rstar: L = log R*/R), three denominators, intervals, Delta_10 / Delta_30 with intervals."""
    idx, nD, nG, B = ctx.idx, ctx.nD, ctx.nG, ctx.B
    out = {}; dcov = {}
    for setting in (("cal", "cons", "rstar", "rfix") if not run1 else ("cal",)):
        name = "logrv" if setting == "rstar" else "nis"
        out[setting] = {}; dcov[setting] = {}
        for lb in ctx.hyp_levels(setting):
            win = R.window_of(lb)
            num = ctx.paired(lb, setting, "fault", name, win); cal = ctx.vec("base", setting, "cal", name, win)
            e = R.effect_size_full(num, cal, nD, nG, R.HYP_NO["d_table"], R.LEVEL_NO[lb], B=B)
            e.pop("rep_D1", None); e["n_failed"] = idx.n_failed(lb, setting, "fault"); e["window"] = win
            e["base_mean_cal"] = float(cal.x.mean()) if len(cal) else float("nan"); e["base_sd_cal"] = R.sd_ddof1(cal.x)       # of the statistic d uses (log R*/R at R*)
            bn = ctx.vec("base", setting, "cal", "nis", win); e["base_nis_mean"] = float(bn.x.mean()) if len(bn) else float("nan"); e["base_nis_sd"] = R.sd_ddof1(bn.x)   # [3.7] baseline NIS (mean, SD)
            allb = ctx.vec("base", setting, "all", name, win)                       # [3.2] sensitivity: sigma_ref(all) = all fault-free runs (calibration, check group, fault-world baselines)
            e["sigma_all"] = R.sd_ddof1(allb.x); e["d_all"] = e["N"] / e["sigma_all"] if (np.isfinite(e["sigma_all"]) and e["sigma_all"] > 0) else float("nan")
            rvs = [r["rv"] for r in idx.runs_of(lb, setting, "fault") if r.get("rv")]; e["rv_median"] = float(np.median(rvs)) if rvs else float("nan")
            out[setting][lb] = e
            dcov[setting][lb] = {}
            for T in (10, 30, 60):
                dd = idx.delta_cov(lb, setting, T, "fault"); dm = R.delta_drive_means(dd)
                v = R.delta_cov_vec(idx, lb, setting, T)
                dcov[setting][lb][T] = dict(mean=float(np.nanmean(dm)) if np.isfinite(dm).any() else float("nan"),
                                            ci=R.mean_ci_drive(dd, B=B, hyp=R.HYP_NO["H1"], level_no=R.LEVEL_NO[lb]) if (B and np.isfinite(dm).sum() > 2) else (np.nan, np.nan),
                                            ci_donor=R.delta_cov_donor_ci(v, nD, nG, R.HYP_NO["H1"], R.LEVEL_NO[lb], B) if B else (np.nan, np.nan))
    return out, dcov


# ---- detectors a, b, d, d-u, j, sequences --------------------------------------------------------------------------------
BOOT_KEYS = ("a", "b", "d", "du")             # detectors with bootstrap intervals / upper bounds at every level (the others: point estimates, V4)
UNPAIRED = {"a": ("nis", "two", 0.05), "a_up": ("nis", "up", 0.05), "a_dn": ("nis", "dn", 0.05), "a10": ("nis", "two", 0.10),
            "du": ("nisv", "up", 0.05), "du2": ("nisv", "two", 0.05), "j_en": ("j_en", "two", 0.05), "j_full": ("j_full", "two", 0.05)}
PAIRED = {"b": ("nis", "two", 0.05), "b_along": ("along", "two", 0.05), "b_corr": ("corr", "two", 0.05), "d": ("nisv", "up", 0.05), "d2": ("nisv", "two", 0.05)}   # [4.2] b: NIS mean (main), along-track mean, NIS-speed correlation
HYP_OF = {"a": "det_a", "a10": "det_a", "b": "det_b", "d": "det_d", "du": "det_d"}
SEQ_MODE = {"c1": "up", "c2": "up", "c3": "up", "c3dn": "dn", "c1d": "up", "c3d": "up", "c4a": "up", "c4b": "two"}


def section_detectors(ctx, levels, with_series=True):
    """[4.1, 4.2, 4.5, 4.6] detectors on the cal setting at every level.  Returns dict key -> {label: eval dict}, plus the recipe (12-seed) versions of b and d."""
    idx, nD, B = ctx.idx, ctx.nD, ctx.B
    res = defaultdict(dict)
    have_vel = with_series and any("nisv" in (r.get("x", {}).get("init") or {}) for r in idx.runs)      # design 5.8 item 5: speed NIS (d, d-u) and J come from the series: INVALID if V2 fails
    keys = list(UNPAIRED) + list(PAIRED)
    for lb in levels:
        win = R.window_of(lb); ln = R.LEVEL_NO[lb]
        for k in keys:
            if k in ("du", "du2", "d", "d2") and not have_vel:
                continue
            if k in ("j_en", "j_full") and not with_series or k in ("j_en", "j_full") and not any((r.get("x", {}).get("init") or {}).get("j_en") is not None for r in idx.runs):
                continue
            Bk = B if (k in BOOT_KEYS or (k == "a10" and lb in R.H2_LEVELS)) else 0
            hyp = R.HYP_NO[HYP_OF.get(k, "det_a")]
            if k in UNPAIRED:
                name, mode, alpha = UNPAIRED[k]
                cal = ctx.vec("base", "cal", "cal", name, win); val = ctx.vec("base", "cal", "val", name, win); fa = ctx.vec(lb, "cal", "fault", name, win)
                res[k][lb] = R.unpaired_eval(cal, val, fa, nD, mode, alpha, hyp=hyp, level_no=ln, B=Bk)
            else:
                name, mode, alpha = PAIRED[k]
                cal = ctx.pairs("cal", "cal", name, win); val = ctx.pairs("cal", "val", name, win); fd = ctx.paired(lb, "cal", "fault", name, win)
                res[k][lb] = R.paired_eval(cal, val, fd, nD, mode, alpha, hyp=hyp, level_no=ln, B=Bk)
            res[k][lb]["window"] = win
        # [4.1] sensitivity: thresholds from ALL fault-free runs (not verifiable, no false-alarm check)
        res["a_all"][lb] = R.unpaired_eval(ctx.vec("base", "cal", "all", "nis", win), R.empty_vec(), ctx.vec(lb, "cal", "fault", "nis", win), nD, "two", 0.05); res["a_all"][lb]["window"] = win
        # run-1 recipe (12 seeds): fault-world baselines + first 6 calibration seeds [4.2]; the false-alarm check is not possible for it
        for k, (name, mode, alpha) in (("b_r1", PAIRED["b"]), ("d_r1", PAIRED["d"]), ("d2_r1", PAIRED["d2"])):
            if name == "nisv" and not have_vel:
                continue
            cal = R.seed_pair_diff_vec(ctx.vec("base", "cal", R.RUN1_RECIPE_SEEDS if idx.cfg["fault"] == R.FAULT_SEEDS else tuple(idx.cfg["fault"]) + tuple(idx.cfg["cal"])[:6], name, win))
            fd = ctx.paired(lb, "cal", "fault", name, win)
            res[k][lb] = R.paired_eval(cal, R.empty_vec(), fd, nD, mode, alpha); res[k][lb]["window"] = win
    return dict(res)


def v4_table(det, levels):
    """[4.0 item 4, 6.1 V4] false-alarm rate on the validation group for every detector and window: the same for every level of a window, so taken from the first level present."""
    out = {}
    for k, per in det.items():
        for lb, e in per.items():
            if e["n_val"] == 0 or k == "a10":         # versions without a check group (run-1 recipe, all-runs thresholds) and the nominal-10 % thresholds [4.0 item 7: no V4 of their own] are not gated
                continue
            w = e.get("window") or R.window_of(lb)
            out.setdefault((k, w), dict(fa=e["fa"], n_val=e["n_val"], ok=e["v4"], thr=e["thr"]))
    return out


def section_setting_detectors(ctx):
    """[3.7] detection power a (unpaired two-sided) and b (paired two-sided, 16-seed thresholds) for the T-R levels at cons, R* and rfix, each with its OWN calibration group; false-alarm rates
    on the check group are reported (V4 flag, descriptive for these settings)."""
    idx, nD = ctx.idx, ctx.nD; out = {}
    for st in ("cons", "rstar", "rfix"):
        out[st] = {}
        for lb in R.TABLE_TR_LEVELS:
            if not idx.runs_of(lb, st, "fault"):
                continue
            win = R.window_of(lb)
            a = R.unpaired_eval(ctx.vec("base", st, "cal", "nis", win), ctx.vec("base", st, "val", "nis", win), ctx.vec(lb, st, "fault", "nis", win), nD, "two", 0.05)
            b = R.paired_eval(ctx.pairs(st, "cal", "nis", win), ctx.pairs(st, "val", "nis", win), ctx.paired(lb, st, "fault", "nis", win), nD, "two", 0.05)
            out[st][lb] = dict(a=a["power"], b=b["power"], fa_a=a["fa"], fa_b=b["fa"], v4_a=a["v4"], v4_b=b["v4"])
    return out


def section_late_monitoring(ctx):
    """[2.3] biasdrift_late: the general statistics use the init window; the monitoring-segment (t >= t0 + 860 s) versions of a, d-u and d are reported as description.  Thresholds come from the
    calibration group in the 'bias' window (their own window starts at t0 + 360 s, so the paired d mixes two window lengths: descriptive only)."""
    idx, nD = ctx.idx, ctx.nD; out = {}
    for lb in ("biasdrift_late:6", "biasdrift_late:16"):
        if not idx.runs_of(lb, "cal", "fault"):
            continue
        row = {}
        for k, name, mode, paired in (("a", "nis", "two", False), ("du", "nisv", "up", False), ("d", "nisv", "up", True)):
            if name == "nisv" and not any("nisv" in (r.get("x", {}).get("bias") or {}) for r in idx.runs_of(lb, "cal", "fault")):
                continue
            if paired:
                e = R.paired_eval(ctx.pairs("cal", "cal", name, "bias"), ctx.pairs("cal", "val", name, "bias"), ctx.paired(lb, "cal", "fault", name, "bias"), nD, mode, 0.05)
            else:
                e = R.unpaired_eval(ctx.vec("base", "cal", "cal", name, "bias"), ctx.vec("base", "cal", "val", name, "bias"), ctx.vec(lb, "cal", "fault", name, "bias"), nD, mode, 0.05)
            row[k] = dict(power=e["power"], fa=e["fa"], v4=e["v4"])
        out[lb] = row
    return out


def section_h4_fa(ctx, v4s):
    """[4.3] false alarms of c1 and c3 together (main parameters): share of check-group runs on which EITHER exceeds its calibration-group threshold, per window (design: 'up to about 10 %')."""
    idx = ctx.idx; out = {}
    k1, k3 = f"c1|{R.KAPPA_MAIN:g}|pos", f"c3|{R.WIN_MAIN}|pos"
    for win in ("init", "bias"):
        cal = idx.runs_of("base", "cal", "cal"); val = idx.runs_of("base", "cal", "val")
        t = {}
        for k in (k1, k3):
            t[k] = R.quantile_thresholds([R.getter(f"det:{k}", win)(r) for r in cal], 0.05)
        hit = []
        for r in val:
            v = {k: R.getter(f"det:{k}", win)(r) for k in (k1, k3)}
            if all(np.isfinite(x) for x in v.values()):
                hit.append(any(bool(R.rejects(v[k], t[k], "up")) for k in v))
        out[win] = dict(rate=float(np.mean(hit)) if hit else float("nan"), n=len(hit))
    return out


def section_L(ctx):
    """[4.7 L, 3.6] R* setting: paired two-sided power of L = log(R*/R) with seed-pair thresholds of the calibration group (check-group false-alarm rate reported; descriptive for R*)."""
    idx, nD = ctx.idx, ctx.nD; out = {}
    lv = ctx.hyp_levels("rstar")
    if not lv:
        return out
    calp = ctx.pairs("rstar", "cal", "logrv", "init"); valp = ctx.pairs("rstar", "val", "logrv", "init")
    for lb in lv:
        fd = ctx.paired(lb, "rstar", "fault", "logrv", "init")
        if len(fd):
            e = R.paired_eval(calp, valp, fd, nD, "two", 0.05); out[lb] = dict(power=e["power"], fa=e["fa"])
    return out


def section_v4_reverse(ctx, levels, with_series=True):
    """[4.0 item 2] robustness (not a gate): thresholds from the check group, false-alarm rate on the calibration group, for a (two-sided), b (paired, two-sided), d (paired, one-sided) and the
    speed NIS unpaired one-sided, per window.  Also the per-drive false-alarm rate of the speed detectors d and d-u (check group) [4.5]."""
    idx, nD = ctx.idx, ctx.nD; out = {}; perdrive = {}
    for win in ("init", "bias"):
        for k, (name, mode, alpha, paired) in dict(a=("nis", "two", 0.05, False), b=("nis", "two", 0.05, True), d=("nisv", "up", 0.05, True), du=("nisv", "up", 0.05, False)).items():
            if name == "nisv" and not (with_series and any("nisv" in (r.get("x", {}).get("init") or {}) for r in idx.runs)):
                continue
            v_cal = ctx.vec("base", "cal", "val", name, win); v_val = ctx.vec("base", "cal", "cal", name, win)
            if paired:
                v_cal, v_val = R.seed_pair_diff_vec(v_cal), R.seed_pair_diff_vec(v_val)
            if not len(v_cal) or not len(v_val):
                continue
            thr = R.quantile_thresholds(v_cal.x, alpha); fa = float(R.rejects(v_val.x, thr, mode).mean())
            out[f"{k}|{win}"] = dict(fa=fa, ok=R.v4_pass(fa))
            if k in ("d", "du") and win == "init":
                tc = R.quantile_thresholds((R.seed_pair_diff_vec(ctx.vec("base", "cal", "cal", "nisv", win)) if paired else ctx.vec("base", "cal", "cal", "nisv", win)).x, alpha)
                chk = R.seed_pair_diff_vec(ctx.vec("base", "cal", "val", "nisv", win)) if paired else ctx.vec("base", "cal", "val", "nisv", win)
                rej = R.rejects(chk.x, tc, mode).astype(float)
                perdrive[k] = {idx.drives[i]: float(m) for i, m in enumerate(R.drive_mean_vec(R.Vec(chk.d, chk.s, chk.g, rej), nD)[0]) if np.isfinite(m)}
    return out, perdrive


def section_seq_detectors(ctx, levels):
    """[4.3, 4.4] every sequence statistic: unpaired thresholds from the calibration group (95th percentile, or 5th for the window minimum), V4 on the validation group, power at every
    level.  Returns (power {stat key: {label: eval}}, v4 {(stat key, window): dict}).  Levels without sequences are skipped."""
    idx, nD = ctx.idx, ctx.nD
    out = {}; v4 = {}
    sample = next((r for r in idx.runs if r.get("det")), None)
    if sample is None:
        return out, v4
    keys = sorted(sample["det"]["init"].keys())
    for key in keys:
        mode = SEQ_MODE.get(key.split("|")[0])
        if mode is None:
            continue
        if key.startswith("c0|"):
            continue
        alpha = 0.05                                       # one-sided 5 %; two-sided (c4b): 2.5 % per tail
        out[key] = {}
        for lb in levels:
            win = R.window_of(lb) if not lb.startswith("biasdrift_late") else "init"
            nm = f"det:{key}"
            cal = ctx.vec("base", "cal", "cal", nm, win); val = ctx.vec("base", "cal", "val", nm, win); fa = ctx.vec(lb, "cal", "fault", nm, win)
            e = R.unpaired_eval(cal, val, fa, nD, mode, alpha, B=0); e["window"] = win; e["n_total"] = len(idx.runs_of(lb, "cal", "fault")); e["n_excluded"] = e["n_total"] - e["n"]; out[key][lb] = e
            v4.setdefault((key, win), dict(fa=e["fa"], n_val=e["n_val"], ok=e["v4"], n_cal=len(cal)))
        for win in ("init", "bias"):
            if (key, win) not in v4:
                nm = f"det:{key}"; cal = ctx.vec("base", "cal", "cal", nm, win); val = ctx.vec("base", "cal", "val", nm, win)
                thr = R.quantile_thresholds(cal.x, alpha); fa = float(R.rejects(val.x, thr, mode).mean()) if len(val) else float("nan")
                v4[(key, win)] = dict(fa=fa, n_val=len(val), ok=R.v4_pass(fa), n_cal=len(cal))
    return out, v4


def section_c0(ctx, levels):
    """[4.3 c0] Tanil-style theoretical-threshold statistic: share of runs exceeding the chi2(2k) 95th percentile at the window end / at any time (descriptive; baseline and the H2 levels)."""
    idx, nD = ctx.idx, ctx.nD
    out = {}
    for lb in ["base"] + [l for l in R.H2_LEVELS if l in levels]:
        row = {}
        for k in ("c0|end", "c0|any"):
            win = R.window_of(lb) if lb != "base" else "init"
            grp = "cal" if lb == "base" else "fault"
            v = ctx.vec(lb, "cal", grp, f"det:{k}", win)
            row[k] = R.mean_of_drive_means(v, nD) if len(v) else float("nan")
        out[lb] = row
    return out


def section_x1(ctx, v4_seq):
    """[4.4 X1] biasdrift_late: c4a / c4b power with the run's own reference segment (position and speed NIS), V4 on the validation group, the validity gate (speed c4a at k=16 >= 0.8),
    and the comparison with detector a / d-u on the same runs.  Returns dict."""
    idx, nD = ctx.idx, ctx.nD
    if not any(idx.runs_of(lb, "cal", "fault") for lb in ("biasdrift_late:6", "biasdrift_late:16")):
        return dict(available=False)
    out = dict(available=True, power={}, v4={}, n_excluded={}, n_ref_ok={})
    main = f"{R.KAPPA_MAIN:g}"
    for yt in ("pos", "vel"):
        for stat, mode in ((f"c4a|{main}|{yt}", "up"), (f"c4b|{yt}", "two")):
            nm = f"det:{stat}"; cal = ctx.vec("base", "cal", "cal", nm, "init"); val = ctx.vec("base", "cal", "val", nm, "init")
            thr = R.quantile_thresholds(cal.x, 0.05); fa = float(R.rejects(val.x, thr, mode).mean()) if len(val) else float("nan")
            out["v4"][stat] = dict(fa=fa, ok=R.v4_pass(fa), n_cal=len(cal), n_val=len(val))
            for lb in ("biasdrift_late:6", "biasdrift_late:16"):
                fa_v = ctx.vec(lb, "cal", "fault", nm, "init")
                e = R.unpaired_eval(cal, val, fa_v, nD, mode, 0.05)
                out["power"][(stat, lb)] = e["power"]; out["n_ref_ok"][(stat, lb)] = len(fa_v); out["n_excluded"][(stat, lb)] = len(idx.runs_of(lb, "cal", "fault")) - len(fa_v)
    # all grid of kappa for the position / speed c4a (descriptive)
    grid = {}
    for yt in ("pos", "vel"):
        for c in R.KAPPA_GRID:
            stat = f"c4a|{c:g}|{yt}"; nm = f"det:{stat}"; cal = ctx.vec("base", "cal", "cal", nm, "init"); val = ctx.vec("base", "cal", "val", nm, "init")
            for lb in ("biasdrift_late:6", "biasdrift_late:16"):
                e = R.unpaired_eval(cal, val, ctx.vec(lb, "cal", "fault", nm, "init"), nD, "up", 0.05); grid[(stat, lb)] = dict(power=e["power"], fa=e["fa"], v4=e["v4"])
    out["grid"] = grid
    # comparison: detector a and d-u on the same runs (init window)
    comp = {}
    for k, nm, mode in (("a", "nis", "two"), ("du", "nisv", "up")):
        cal = ctx.vec("base", "cal", "cal", nm, "init"); val = ctx.vec("base", "cal", "val", nm, "init")
        for lb in ("biasdrift_late:6", "biasdrift_late:16"):
            comp[(k, lb)] = R.unpaired_eval(cal, val, ctx.vec(lb, "cal", "fault", nm, "init"), nD, mode, 0.05)["power"]
    out["compare"] = comp
    out["cov_eff"] = {lb: {T: float(np.nanmean(R.delta_drive_means(idx.delta_cov(lb, "cal", T, "fault", cov_key="cov_eff")))) for T in (10, 30)} for lb in ("biasdrift_late:6", "biasdrift_late:16")}
    gate_ok = bool(np.isfinite(out["power"].get((f"c4a|{main}|vel", "biasdrift_late:16"), np.nan)) and out["power"][(f"c4a|{main}|vel", "biasdrift_late:16")] >= R.X1_GATE_POWER)
    pos_stats = [f"c4a|{main}|pos", "c4b|pos"]                      # a position statistic counts only if it passed V4 itself (as n_seq counts only statistics that passed V4)
    ok_stats = [s_ for s_ in pos_stats if out["v4"][s_]["ok"]]
    best = lambda lb: max([out["power"].get((s_, lb), np.nan) for s_ in ok_stats if np.isfinite(out["power"].get((s_, lb), np.nan))] or [float("nan")])
    out.update(gate_ok=gate_ok, v4_pos_ok=bool(ok_stats), v4_pos_stats_ok=ok_stats, best_pos_k6=best("biasdrift_late:6"), best_pos_k16=best("biasdrift_late:16"),
               verdict=R.x1_verdict(bool(ok_stats), gate_ok, best("biasdrift_late:6"), best("biasdrift_late:16"), cusum_ok=f"c4a|{main}|pos" in ok_stats))
    return out


# ---- b0 (X3) ------------------------------------------------------------------------------------------------------------------
def section_b0(ctx, levels):
    """[4.2 b0 / X3] same-world paired differences of delay:0.001 (1 ms) minus base: mean, SD and the 2.5 % / 97.5 % quantiles (per window), then the share of worlds whose paired difference
    at each level lies OUTSIDE that band.  Named 'share outside the 1 ms perturbation band', never compared with 0.4, never called detection power (design s4.2)."""
    idx, nD = ctx.idx, ctx.nD
    if not idx.runs_of("delay:0.001", "cal", "fault"):
        return dict(available=False)
    out = dict(available=True, band={}, share={})
    for win in ("init", "bias"):
        v = ctx.paired("delay:0.001", "cal", "fault", "nis", win)
        if len(v) < 3:
            continue
        thr = R.quantile_thresholds(v.x, 0.05)
        out["band"][win] = dict(n=len(v), mean=float(v.x.mean()), sd=R.sd_ddof1(v.x), lo=thr["lo"], hi=thr["hi"])
    for lb in levels:
        win = R.window_of(lb)
        if win not in out["band"]:
            continue
        fd = ctx.paired(lb, "cal", "fault", "nis", win); b = out["band"][win]
        rej = R.rejects(fd.x, dict(lo=b["lo"], hi=b["hi"]), "two").astype(float)
        out["share"][lb] = R.power_point(R.Vec(fd.d, fd.s, fd.g, rej), nD)
    return out


# ---- mechanism (design 5) -----------------------------------------------------------------------------------------------------
def section_mech(ctx, levels, d_cal):
    """[5.2-5.5] rho0 from the calibration group, Pred-1 / Pred-2 / Pred-R / zero prediction with the agreement criterion at every level, decomposition, sets, scatter statistics, baseline
    decomposition (X4)."""
    idx, nD, B = ctx.idx, ctx.nD, ctx.B
    cal_runs = idx.runs_of("base", "cal", "cal")
    if not cal_runs or not any(r.get("mech", {}).get("rho") is not None for r in cal_runs):
        return dict(available=False)
    rho0 = R.rho0_from_runs(cal_runs); trR_cal = R.trR_cal_from_runs(cal_runs); D = R.mech_D(rho0, trR_cal)
    if not (np.isfinite(rho0) and np.isfinite(D)):
        return dict(available=False)
    out = dict(available=True, rho0=rho0, trR_cal=trR_cal, D=D, level={}, sets={})
    pv, pv1, ov = [], [], []
    for lb in levels:
        if lb.startswith("biasdrift_late") or lb == "delay:0.001":
            continue
        T = R.mech_world_table(idx, lb, rho0, trR_cal)
        if not len(T["obs"]):
            continue
        sig = d_cal[lb]["sigma_D1"]; obs = float(R.mean_of_drive_means(R._tv(T, "obs"), nD)); ln = R.LEVEL_NO[lb]
        row = dict(obs=obs, sigma_ref=sig, n=int(len(T["obs"])), tol=R.mech_tol(sig, obs))
        row["pred1"] = R.mech_agreement(T, "pred1", sig, obs, nD, R.HYP_NO["mech"], ln, B)
        row["pred2"] = R.mech_agreement(T, "pred2", sig, obs, nD, R.HYP_NO["mech"], ln, B)
        row["zero"] = R.mech_agreement(T, "zero", sig, obs, nD, R.HYP_NO["mech"], ln, B)
        if lb in R.RSCALE_LEVELS:
            row["predR"] = R.mech_agreement(T, "predR", sig, obs, nD, R.HYP_NO["mech"], ln, B)
        row["decomp"] = dict(obs=obs, t_e2=R.mean_of_drive_means(R._tv(T, "t_e2"), nD), t_noise=R.mean_of_drive_means(R._tv(T, "t_noise"), nD),
                             t_cross=R.mean_of_drive_means(R._tv(T, "t_cross"), nD), de2=R.mean_of_drive_means(R._tv(T, "de2"), nD))
        row["decomp"]["sum"] = row["decomp"]["t_e2"] + row["decomp"]["t_noise"] + row["decomp"]["t_cross"]
        out["level"][lb] = row
        pv.append(R.Vec(T["d"].astype(int), T["s"].astype(int), T["g"].astype(int), T["pred2"])); ov.append(R._tv(T, "obs"))
        pv1.append(R.Vec(T["d"].astype(int), T["s"].astype(int), T["g"].astype(int), T["pred1"]))
    if len(pv) >= 3:
        out["scatter"] = R.mech_scatter_stats(pv, ov, nD, B=B)
        out["scatter"]["levels"] = [lb for lb in levels if lb in out["level"]]
        out["scatter_pred1"] = R.mech_scatter_stats(pv1, ov, nD, B=B)
    # sets and H6
    zero_ag = {lb: out["level"][lb]["zero"]["agree"] for lb in out["level"]}; p2_ag = {lb: out["level"][lb]["pred2"]["agree"] for lb in out["level"]}
    p1_ag = {lb: out["level"][lb]["pred1"]["agree"] for lb in out["level"]}
    rs = {lb: out["level"][lb]["predR"]["agree"] for lb in R.RSCALE_LEVELS if lb in out["level"] and "predR" in out["level"][lb]}
    out["H6"] = R.h6_verdict([lb for lb in R.SET_FIT2 if lb in out["level"]], zero_ag, p2_ag, rs)
    cnt = lambda lbls, ag, want: sum(1 for lb in lbls if lb in ag and ag[lb] == want)
    out["sets"] = dict(
        M1=dict(n=cnt(R.SET_FIT1, p1_ag, True), of=len([l for l in R.SET_FIT1 if l in p1_ag])),
        M3=dict(n=cnt(R.SET_FAIL1, p1_ag, False), of=len([l for l in R.SET_FAIL1 if l in p1_ag])),
        M4=dict(n=cnt(R.SET_FAIL2, p2_ag, False), of=len([l for l in R.SET_FAIL2 if l in p2_ag])),
        M2=dict(n=cnt(R.SET_FIT2, p2_ag, True), of=len([l for l in R.SET_FIT2 if l in p2_ag])))
    out["kinds"] = dict(floor=sum(1 for lb in R.SET_FIT2 if lb in out["level"] and out["level"][lb]["pred2"]["kind"] == "floor" and out["level"][lb]["pred2"]["agree"]),
                        proportional=sum(1 for lb in R.SET_FIT2 if lb in out["level"] and out["level"][lb]["pred2"]["kind"] == "proportional" and out["level"][lb]["pred2"]["agree"]))
    # baseline decomposition (X4): calibration and validation groups, cal baseline
    base = {}
    for grp in ("cal", "val"):
        rs_ = [r for r in idx.runs_of("base", "cal", grp) if r.get("mech", {}).get("init")]
        if not rs_:
            continue
        m = lambda k: float(np.mean([r["mech"]["init"][k] for r in rs_]))
        nis = float(np.mean([r["x"]["init"]["nis"] for r in rs_]))
        base[grp] = dict(n=len(rs_), noise=m("nn2") / D, cross=-2 * m("ne") / D, e2=m("e2") / D, nu2=m("nu2") / D, nis=nis)
        base[grp]["sum"] = base[grp]["noise"] + base[grp]["cross"] + base[grp]["e2"]
    out["baseline_decomp"] = base
    return out


# ---- forks (design 5.6) -------------------------------------------------------------------------------------------------------
def section_forks(ctx, levels, D=None):
    """[5.6, H7] Delta err^2(T) curves (matched forks by t_abs), N_T in NIS units, log-slopes, the trP / err^2 ratio of the Q class, and the 1 s consistency (fork vs series)."""
    idx, nD, B = ctx.idx, ctx.nD, ctx.B
    if not any(r.get("fork") is not None for r in idx.runs):
        return dict(available=False)
    out = dict(available=True, level={}, ratio_q={})
    out["D"] = D
    for lb in levels:
        per_T = {T: ([], [], [], []) for T in R.KEEP_T}; nmatch = []; ratios = {T: [] for T in R.KEEP_T}
        for r in idx.runs_of(lb, "cal", "fault"):
            b = idx.rec.get(("base", "cal", r["drive"], r["seed"]))
            if b is None or b.get("failed") or r.get("fork") is None or b.get("fork") is None:
                continue
            g = R.fork_growth_world(r["fork"][1], b["fork"][1], r["fork"][0]) if r["fork"][0] == b["fork"][0] else None
            if g is None:
                continue
            nmatch.append((g["n_match"], len(r["fork"][1])))
            for T in R.KEEP_T:
                if np.isfinite(g["d_err2"][T]):
                    per_T[T][0].append(idx.di[r["drive"]]); per_T[T][1].append(r["seed"]); per_T[T][2].append(idx.gi.get(r.get("donor"), -1)); per_T[T][3].append(g["d_err2"][T])
                if np.isfinite(g["ratio_fault"][T]):
                    ratios[T].append((idx.di[r["drive"]], g["ratio_fault"][T]))
        vecs = {T: R.Vec(np.array(a[0], int), np.array(a[1], int), np.array(a[2], int), np.array(a[3], float)) for T, a in per_T.items()}
        gs = R.growth_summary(vecs, nD, R.HYP_NO["H7"], R.LEVEL_NO[lb], B=B)
        gs["n_match_total"] = int(sum(m for m, _ in nmatch)); gs["n_fork_total"] = int(sum(n for _, n in nmatch))
        if D:
            for T in gs["T"]:
                gs["T"][T]["N_T"] = gs["T"][T]["mean"] / D
        if R.CLASS_OF[lb] in ("biasdrift", "biasdrift_late"):            # [5.6] variant: only forks with in_eff = 1
            ge = {T: [] for T in R.KEEP_T}; ne = 0
            for r in idx.runs_of(lb, "cal", "fault"):
                b = idx.rec.get(("base", "cal", r["drive"], r["seed"]))
                if b is None or b.get("failed") or r.get("fork") is None or b.get("fork") is None or r["fork"][0] != b["fork"][0]:
                    continue
                g2 = R.fork_growth_world(r["fork"][1], b["fork"][1], r["fork"][0], in_eff_only=True); ne += g2["n_match"]
                for T in R.KEEP_T:
                    if np.isfinite(g2["d_err2"][T]):
                        ge[T].append((idx.di[r["drive"]], g2["d_err2"][T]))
            gs["in_eff"] = dict(n_match_total=int(ne), mean={T: (R.mean_of_drive_means(R.Vec(np.array([a for a, _ in v], int), np.zeros(len(v), int), np.zeros(len(v), int), np.array([x for _, x in v], float)), nD) if v else float("nan")) for T, v in ge.items()})
        out["level"][lb] = gs
        if lb.startswith("qscale") or lb == "base":
            out["ratio_q"][lb] = {T: (float(np.mean([v for _, v in ratios[T]])) if ratios[T] else float("nan")) for T in R.KEEP_T}
    # fault-free baseline of the calibration group: trP_T / err_T^2
    rb = {T: [] for T in R.KEEP_T}
    for r in idx.runs_of("base", "cal", "cal"):
        if r.get("fork") is not None:
            g = R.fork_growth_world(r["fork"][1], r["fork"][1], r["fork"][0])
            for T in R.KEEP_T:
                if np.isfinite(g["ratio_fault"][T]):
                    rb[T].append(g["ratio_fault"][T])
    out["ratio_q"]["base"] = {T: (float(np.mean(v)) if v else float("nan")) for T, v in rb.items()}
    return out


# ---- J&P descriptive (X2), lag-1 / Ljung-Box -----------------------------------------------------------------------------------------
def section_jp(ctx, levels, det, seq_det):
    """[4.6 X2] J^EN and J^full: run-mean detectors (unpaired two-sided) and N = 60 window maxima come from the generic detector tables; here the per-update ratio J^EN / NIS median and the
    correlation of the run means in the calibration group."""
    idx = ctx.idx
    cal_runs = [r for r in idx.runs_of("base", "cal", "cal") if r.get("seq") is not None]
    if not cal_runs:
        return dict(available=False)
    ratio = np.concatenate([r["seq"]["j_en"] / r["seq"]["y_pos"] for r in cal_runs if len(r["seq"]["y_pos"])])
    ratio = ratio[np.isfinite(ratio)]
    mj = np.array([r["x"]["init"]["j_en"] for r in cal_runs]); mn = np.array([r["x"]["init"]["nis"] for r in cal_runs])
    mjf = np.array([r["x"]["init"]["j_full"] for r in cal_runs])
    return dict(available=True, ratio_median=float(np.median(ratio)), corr_run_means=float(np.corrcoef(mj, mn)[0, 1]) if len(mj) > 2 else float("nan"),
                corr_full=float(np.corrcoef(mjf, mn)[0, 1]) if len(mj) > 2 else float("nan"), n_runs=len(cal_runs),
                rho_equiv=1.0 / (1.0 + R.rho0_from_runs(cal_runs)))


def section_dependence(ctx, levels):
    """[4.3 (d)] lag-1 autocorrelation and Ljung-Box Q(10) of the standardised position innovation: description only, calibration-group baseline and the H2 levels (mean over runs)."""
    idx = ctx.idx
    out = {}
    for lb in ["base"] + [l for l in R.H2_LEVELS if l in levels]:
        grp = "cal" if lb == "base" else "fault"; win = R.window_of(lb) if lb != "base" else "init"
        a1, lbq = [], []
        for r in idx.runs_of(lb, "cal", grp):
            s = r.get("seq")
            if s is None:
                continue
            w = R.seq_window(s, win)
            a1.append(R.lag1_autocorr(w["z_E"], w["z_N"], w["t"])); lbq.append(R.lb_innov(w["z_E"], w["z_N"]))
        a1 = [v for v in a1 if np.isfinite(v)]; lbq = [v for v in lbq if np.isfinite(v)]
        if a1 and lbq:
            out[lb] = dict(lag1=float(np.mean(a1)), lb10=float(np.mean(lbq)), n=len(a1))
    return out


def section_v6(ctx):
    """[6.1 V6] donor-date main effect on Delta_30 for bias k=16 and gap 4 s: additive OLS Delta ~ C(drive) + C(donor), type II (drop-one) F; and Delta ~ C(drive) + C(seed)."""
    idx = ctx.idx; out = {}
    for lb in ("biasdrift:16", "gap:4"):
        v = R.delta_cov_vec(idx, lb, "cal", 30)
        if len(v) < 10:
            continue
        out[lb] = dict(n=int(len(v)), donor=R.drop_one_F(v.x, dict(drive=v.d, donor=v.g), "donor"), seed=R.drop_one_F(v.x, dict(drive=v.d, seed=v.s), "seed"))
    return out


# ---- recipe-based pieces: P4 (F2) and P6 (classification stability) ---------------------------------------------------------------------
def recipe_seeds(idx):
    """[4.2] 'run 1 recipe': the 12 fault-free seeds = fault-world baselines + the first 6 calibration seeds (registered: 3003-3014)."""
    return tuple(idx.cfg["fault"]) + tuple(idx.cfg["cal"])[:6]


def section_recipe(ctx, levels, dcov):
    """[6.4 P4, P6] paired two-sided NIS power with the run-1-recipe thresholds (pooled and within-donor), F2 contrast of C2_DESIGN s12.4 on the classes whose H1 hypothesis was rejected
    (computed by the caller), and the 18-setting stability of the 76 (level, T) cases."""
    idx, nD = ctx.idx, ctx.nD; rec = recipe_seeds(idx)
    pooled, donor = {}, {}; by_drive = {}
    for lb in levels:
        if lb not in R.GRID_LEVELS:
            continue
        win = R.window_of(lb)
        calv = ctx.vec("base", "cal", rec, "nis", win); thr = R.quantile_thresholds(R.seed_pair_diff_vec(calv).x, 0.05)
        fd = ctx.paired(lb, "cal", "fault", "nis", win)
        rej = R.rejects(fd.x, thr, "two").astype(float)
        pooled[lb] = R.power_point(R.Vec(fd.d, fd.s, fd.g, rej), nD)
        # per-drive power (for F2)
        m, _ = R.drive_mean_vec(R.Vec(fd.d, fd.s, fd.g, rej), nD)
        by_drive[lb] = {idx.drives[i]: float(m[i]) for i in range(nD) if np.isfinite(m[i])}
        dt = R.within_donor_pair_diffs([(r["drive"], r.get("donor"), x) for r, x in zip(idx.runs_of("base", "cal", rec), [R.getter("nis", win)(r) for r in idx.runs_of("base", "cal", rec)])])
        dthr = {don: R.quantile_thresholds(v, 0.05) for don, v in dt.items()}
        donor[lb] = R.donor_power([(int(d), idx.dates[g] if g >= 0 else None, float(x)) for d, g, x in zip(fd.d, fd.g, fd.x)], dthr, nD, "two")
    cases = {}
    for lb in R.GRID_LEVELS:
        if lb not in pooled:
            continue
        for T in (10, 30):
            cases[(lb, T)] = (dcov["cal"][lb][T]["mean"], pooled[lb], donor[lb])
    return dict(pooled=pooled, donor=donor, by_drive=by_drive, cases=cases)


def f2_for_classes(recipe, rejected_classes, nboot, seed):
    """[6.4 P4] c2_analysis.f2_contrast on top-severity paired two-sided power by drive (registered selection: classes with a Holm-rejected H1 hypothesis) and the all-classes sensitivity."""
    power_cls = {}
    for lb in R.TOP_LEVELS:
        if lb in recipe["by_drive"]:
            power_cls[R.CLASS_OF[lb]] = recipe["by_drive"][lb]
    out = {}
    for nm, sel in (("registered", sorted(rejected_classes)), ("all classes", [c for c in R.CAT_OF])):
        f = an.f2_contrast(power_cls, R.CAT_OF, sel, nboot=nboot, seed=seed)
        out[nm] = dict(diff=f["diff"], lo=f["lo"], hi=f["hi"], n_drives=f["n_drives"], absorbed=f["absorbed"], visible=f["visible"],
                       mean_absorbed=f["mean_absorbed"], mean_visible=f["mean_visible"])
    return out, power_cls


def vote_delta_d(ctx, levels, other, hyp_key):
    """[6.2 H8 / H9] delta d = d(other setting) - d(cal) per level, with a drive-cluster 95 % interval from replicates in which BOTH d are recomputed on the same drive resample.
    Returns {level: (point, lo, hi)} and the detail."""
    idx, nD, nG, B = ctx.idx, ctx.nD, ctx.nG, ctx.B
    out, detail = {}, {}
    for lb in levels:
        win = R.window_of(lb)
        num_o = ctx.paired(lb, other, "fault", "nis", win); cal_o = ctx.vec("base", other, "cal", "nis", win)
        num_c = ctx.paired(lb, "cal", "fault", "nis", win); cal_c = ctx.vec("base", "cal", "cal", "nis", win)
        if not (len(num_o) and len(num_c)):
            continue
        d_o = R.effect_point(num_o, cal_o, nD)[2]; d_c = R.effect_point(num_c, cal_c, nD)[2]
        lo = hi = float("nan")
        if B:
            M = R.count_matrix(R.boot_idx(R.HYP_NO[hyp_key], R.LEVEL_NO[lb], nD, B), nD)
            rep = R.boot_effect(num_o, cal_o, M, nG) - R.boot_effect(num_c, cal_c, M, nG); lo, hi, _ = R.interval(rep)
        out[lb] = (d_o - d_c, lo, hi); detail[lb] = dict(d_other=d_o, d_cal=d_c)
    return out, detail


# ---- the driver ------------------------------------------------------------------------------------------------------------------------
def compute_all(idx, B=R.BOOT_B, log=print, v0_drives=None, v1=None, run1_ref=None):
    """Gates first, then (if V0, V3 pass) every pre-registered analysis.  Returns the result dict (also written to result_r2.json)."""
    t_start = time.time(); ctx = Ctx(idx, B, log)
    res = dict(registered=(tuple(idx.cfg["fault"]) == R.FAULT_SEEDS and tuple(idx.cfg["cal"]) == R.CAL_SEEDS and tuple(idx.cfg["val"]) == R.VAL_SEEDS and B == R.BOOT_B and (v1 or {}).get("status") != "NOT_CHECKED"), B=B, cfg={k: list(v) for k, v in idx.cfg.items()})
    res["gates"] = {}
    drives = v0_drives if v0_drives is not None else R.DRIVES
    g = res["gates"]
    g["V0"] = R.v0_completeness(idx.runs, idx.cfg, drives)
    g["V1"] = v1 or dict(status="NOT_CHECKED", detail="no output manifest given")
    v2s = [r["v2"] for r in idx.runs if r.get("v2") is not None]
    fin = lambda xs: [x for x in xs if x is not None and np.isfinite(x)]
    rhos = [v for v in v2s if v.get("rel_rho") is not None]
    g["V2"] = dict(n_checked=len(v2s), n_fail=sum(1 for v in v2s if not v["ok"]), ok=(len(v2s) > 0 and all(v["ok"] for v in v2s)), available=len(v2s) > 0,
                   n_missing_series=sum(1 for v in v2s if v.get("missing_series")),
                   max_rel_mean=max(fin([max(v.get("rel_mean_init", 0), v.get("rel_mean_bias", 0)) for v in v2s]), default=float("nan")),
                   max_rel_nispos=max(fin([v.get("max_rel_nispos_rows") for v in v2s]), default=float("nan")),
                   max_rel_nisvel=max(fin([v.get("max_rel_nisvel_rows") for v in v2s]), default=float("nan")),
                   n_rho_checked=len(rhos), n_rho_missing=sum(1 for v in v2s if v.get("rho_missing")), max_rel_rho=max(fin([v["rel_rho"] for v in rhos]), default=float("nan")))
    res["verdict_overall"] = "ANALYSED"
    if not g["V0"]["ok"]:
        res["verdict_overall"] = "INCOMPLETE"; return res
    if g["V1"]["status"] == "FAIL":                 # design 6.1 V1: the output was not produced by one frozen program / environment -> not analysed
        res["verdict_overall"] = "INVALID (V1: the worlds were not produced by one frozen program and environment; no verdict is given)"; return res
    g["V3"] = R.v3_baseline(idx)
    if not g["V3"]["ok"]:
        res["verdict_overall"] = "INVALID (V3 baseline sanity failed: the whole of R2 is INVALID; the author decides)"
    seq_ok = g["V2"]["ok"]
    if res["verdict_overall"].startswith("INVALID"):
        return res
    log("sequence statistics ...")
    res["seq_fill"] = fill_seq(ctx) if seq_ok else dict(done=False, reason="V2 failed or no series")
    levels = ctx.levels("cal", "fault")
    log("effect sizes ...")
    res["d"], res["dcov"] = section_effect(ctx)
    log("detectors ...")
    res["det"] = section_detectors(ctx, levels, with_series=seq_ok)
    v4 = v4_table(res["det"], levels); res["seq"], v4s = ({}, {})
    if seq_ok and res["seq_fill"].get("done"):
        log("sequence detectors ...")
        res["seq"], v4s = section_seq_detectors(ctx, levels); v4.update({(k, w): v for (k, w), v in v4s.items()})
        res["c0"] = section_c0(ctx, levels)
        res["x1"] = section_x1(ctx, v4s); res["late_monitoring"] = section_late_monitoring(ctx); res["h4_fa"] = section_h4_fa(ctx, v4s)
        res["jp"] = section_jp(ctx, levels, res["det"], res["seq"]); res["dependence"] = section_dependence(ctx, levels)
    res["b0"] = section_b0(ctx, levels)
    res["v4"] = {f"{k}|{w}": v for (k, w), v in v4.items()}
    res["v4_reverse"], res["fa_per_drive"] = section_v4_reverse(ctx, levels, with_series=seq_ok)
    res["L"] = section_L(ctx); res["det_set"] = section_setting_detectors(ctx)
    # ---- V5 positive controls
    d_cal = res["d"]["cal"]
    d_lower = {lb: d_cal[lb]["ci_D1"][0] for lb in R.POS_CONTROL_D if lb in d_cal}
    a_pow = {lb: res["det"]["a"][lb]["power"] for lb in R.POS_CONTROL_A if lb in res["det"].get("a", {})}
    g["V5"] = R.v5_gate(d_lower, a_pow)
    v4ok = lambda k, wins=("init", "bias"): all(v4[(k, w)]["ok"] for w in wins if (k, w) in v4) and any((k, w) in v4 for w in wins)
    hyp = {}
    # ---- H1
    log("H1 ...")
    labT = [(lb, T) for T in (10, 30) for lb in R.TOP_LEVELS]
    t1 = R.delta_tests(idx, labT); hyp["H1"] = dict(tests=t1, **R.h1_verdict(t1))
    for t in t1:
        t["ci_donor"] = res["dcov"]["cal"].get(t["label"], {}).get(t["T"], {}).get("ci_donor")
    # ---- H2
    t2 = R.delta_tests(idx, [(lb, 30) for lb in R.H2_LEVELS]); lv = {}
    for t in t2:
        lb = t["label"]; w = R.window_of(lb)
        a = res["det"]["a"].get(lb, {}); a10 = res["det"]["a10"].get(lb, {})
        lv[lb] = R.h2_level(t["mean"], t["reject"], res["d"]["cal"][lb].get("small_D1", False), a.get("ub95", np.nan), a10.get("ub95", np.nan), bool(v4.get(("a", w), {}).get("ok")), g["V5"]["ok"])
        lv[lb].update(delta30=t["mean"], p_holm=t["p_holm"], d=res["d"]["cal"][lb]["d_D1"], d_ci=res["d"]["cal"][lb]["ci_D1"], d_D2=res["d"]["cal"][lb]["d_D2"],
                      small_D2=res["d"]["cal"][lb].get("small_D2"), ub_a=a.get("ub95"), ub_a10=a10.get("ub95"), power_a=a.get("power"), power_a10=a10.get("power"))
    hyp["H2"] = dict(levels=lv, tests=t2, **R.h2_families(lv)); hyp["H2"]["verdict"] = {"HOLDS": "HEADLINE HOLDS (all four families satisfy the rule)", "DOES NOT HOLD": "HEADLINE DOES NOT HOLD (at least one family has a level whose rule is not met)",
                                "NOT ESTABLISHED": "HEADLINE NOT ESTABLISHED (cannot be judged: thresholds of detector a or the positive controls failed; not a negative result)"}[hyp["H2"]["headline_state"]]
    # ---- H3, H5
    pw = lambda key, lbs: {lb: res["det"].get(key, {}).get(lb, {}).get("power", float("nan")) for lb in lbs}
    hyp["H3"] = R.h3_verdict(pw("b", R.H3_RUN1), v4ok("b")); hyp["H3"]["power_r2"] = pw("b", R.H3_RUN1); hyp["H3"]["power_b_recipe"] = pw("b_r1", R.H3_RUN1)
    if "d" in res["det"]:
        hyp["H5"] = R.h5_verdict(pw("d", R.H5_RUN1), v4ok("d")); hyp["H5"]["power_r2"] = pw("d", R.H5_RUN1); hyp["H5"]["power_d_recipe"] = pw("d_r1", R.H5_RUN1); hyp["H5"]["power_du"] = pw("du", R.H5_RUN1)
    elif not seq_ok:
        hyp["H5"] = dict(verdict="INVALID (V2 failed: the speed NIS comes from the series only; design 5.8 item 5)")
    else:
        hyp["H5"] = dict(verdict="NOT AVAILABLE (no velocity NIS in the data)")
    # ---- H4
    if res["seq"]:
        main_c1, main_c3 = f"c1|{R.KAPPA_MAIN:g}|pos", f"c3|{R.WIN_MAIN}|pos"
        pbl = {"c1": {lb: res["seq"][main_c1][lb]["power"] for lb in R.H2_LEVELS if lb in res["seq"][main_c1]},
               "c3": {lb: res["seq"][main_c3][lb]["power"] for lb in R.H2_LEVELS if lb in res["seq"][main_c3]}}
        v4q = {("c1", w): bool(v4s.get((main_c1, w), {}).get("ok")) for w in ("init", "bias")}; v4q.update({("c3", w): bool(v4s.get((main_c3, w), {}).get("ok")) for w in ("init", "bias")})
        ns, st, nj = R.n_seq(pbl, v4q); hyp["H4"] = dict(n_seq=ns, state=st, not_judged=nj, verdict=R.h4_verdict(ns, st, nj), power=pbl, v4=v4q, either_fa=res.get("h4_fa"))
    else:
        hyp["H4"] = dict(verdict="NOT AVAILABLE (V2 failed or no series): H4 INVALID")
    # ---- H6, H7
    if seq_ok:
        log("mechanism ...")
        res["mech"] = section_mech(ctx, levels, d_cal); hyp["H6"] = dict(res["mech"].get("H6", dict(verdict="NOT AVAILABLE")))
        if "mstar_verdict" in hyp["H6"]:
            hyp["H6"]["verdict"] = f"M*: {hyp['H6']['mstar_verdict']}; M-R: {hyp['H6']['mr_verdict']}"
        D_ = res["mech"].get("D") if res["mech"].get("available") else None
        log("forks ...")
        res["forks"] = section_forks(ctx, levels, D_); hyp["H7"] = dict(verdict="DESCRIPTIVE (no pass condition)")
    else:
        res["mech"] = dict(available=False); res["forks"] = dict(available=False); hyp["H6"] = dict(verdict="INVALID (V2)"); hyp["H7"] = dict(verdict="INVALID (V2)")
    # ---- H8, H9
    log("H8, H9 ...")
    d8, det8 = vote_delta_d(ctx, [lb for lb in R.H8_LEVELS], "cons", "H8"); hyp["H8"] = dict(R.h8_verdict(d8), delta_d=d8, detail=det8)
    d9, det9 = vote_delta_d(ctx, list(R.H2_LEVELS), "rfix", "H9"); hyp["H9"] = dict(R.h9_verdict(d9), delta_d=d9, detail=det9)
    # ---- P rows
    log("P rows ...")
    rec = section_recipe(ctx, levels, res["dcov"]); res["recipe"] = dict(pooled=rec["pooled"], donor=rec["donor"])
    rej_cls = sorted({R.CLASS_OF[t["label"]] for t in t1 if t["reject"]})
    f2, pcls = f2_for_classes(rec, rej_cls, nboot=2000, seed=0)            # run 1's call: f2_contrast defaults (nboot = 2000, seed = 0), same method item by item
    P = {}
    P["P1"] = R.p1_verdict({lb: hyp["H2"]["levels"][lb]["i"] for lb in R.H2_LEVELS})
    P["P2"] = R.p2_verdict(pw("b", R.H2_LEVELS), v4ok("b"))
    P["P3"] = R.p3_verdict(pw("a", ("rscale:1.5", "rscale:2.5", "rscale:4")), pw("b", ("rscale:1.5", "rscale:2.5", "rscale:4")), v4ok("a", ("init",)), v4ok("b", ("init",)))
    P["P4"] = dict(R.p4_verdict(f2["registered"]), f2=f2, classes=rej_cls)
    P["P5"] = R.p5_verdict(t1)
    P["P6"] = {k: v for k, v in R.p6_verdict(rec["cases"]).items() if k != "per"}; P["P6"]["per"] = {f"{k[0]}@T{k[1]}": v for k, v in R.p6_verdict(rec["cases"])["per"].items()}
    P["P7"] = dict(verdict=hyp["H5"]["verdict"], note="= H5")
    P["P8"] = R.p8_verdict(res["det"]["a"].get("rscale:0.5", {}).get("power", np.nan), res["dcov"]["cal"].get("rscale:0.5", {}).get(30, {}).get("mean", np.nan), v4ok("a", ("init",)))
    P["P9"] = R.p9_verdict(g["V3"])
    res["hyp"], res["P"] = hyp, P
    res["V6"] = section_v6(ctx)
    res["run1"] = run1_ref
    res["elapsed_s"] = time.time() - t_start
    return res


def compute_run1_ref(idx1, B=2000, log=print):
    """Run-1 numbers for the side-by-side columns, computed with the SAME functions on the run-1 cells (fault seeds 1000-1005 = the analogue of 3003-3008; baseline-only seeds 1006-1011 =
    the analogue of the calibration group, 6 seeds, no false-alarm check group).  Per level: dNIS, d (D1) with interval, Delta_30, detector a with run-1's own 12-seed absolute
    thresholds, detector b with run 1's 12-seed seed-pair thresholds (Table 4 values), and the velocity detectors d (12 seeds) / d-u (6-seed thresholds) when velocity NIS is present."""
    ctx = Ctx(idx1, B, log); nD, nG = idx1.nD, idx1.nG; out = {}
    all12 = tuple(idx1.cfg["fault"]) + tuple(idx1.cfg["cal"])
    have_vel = any("nisv" in (r.get("x", {}).get("init") or {}) for r in idx1.runs)
    for lb in [l for l in R.GRID_LEVELS if idx1.runs_of(l, "cal", "fault")]:
        win = R.window_of(lb); row = {}
        num = ctx.paired(lb, "cal", "fault", "nis", win); cal = ctx.vec("base", "cal", "cal", "nis", win)
        e = R.effect_size_full(num, cal, nD, nG, R.HYP_NO["d_table"], R.LEVEL_NO[lb], B=B, with_donor=False)
        row.update(dNIS=e["N"], d=e["d_D1"], d_ci=e.get("ci_D1"), d_D2=e["d_D2"])
        dd = idx1.delta_cov(lb, "cal", 30, "fault"); row["d30"] = float(np.nanmean(R.delta_drive_means(dd)))
        dd10 = idx1.delta_cov(lb, "cal", 10, "fault"); row["d10"] = float(np.nanmean(R.delta_drive_means(dd10)))
        fa = ctx.vec(lb, "cal", "fault", "nis", win)
        row["a_abs12"] = R.unpaired_eval(ctx.vec("base", "cal", all12, "nis", win), R.empty_vec(), fa, nD, "two", 0.05)["power"]
        row["b12"] = R.paired_eval(R.seed_pair_diff_vec(ctx.vec("base", "cal", all12, "nis", win)), R.empty_vec(), ctx.paired(lb, "cal", "fault", "nis", win), nD, "two", 0.05)["power"]
        if have_vel:
            row["d12"] = R.paired_eval(R.seed_pair_diff_vec(ctx.vec("base", "cal", all12, "nisv", win)), R.empty_vec(), ctx.paired(lb, "cal", "fault", "nisv", win), nD, "up", 0.05)["power"]
            row["d6"] = R.paired_eval(R.seed_pair_diff_vec(ctx.vec("base", "cal", "cal", "nisv", win)), R.empty_vec(), ctx.paired(lb, "cal", "fault", "nisv", win), nD, "up", 0.05)["power"]
            row["du6"] = R.unpaired_eval(ctx.vec("base", "cal", "cal", "nisv", win), R.empty_vec(), ctx.vec(lb, "cal", "fault", "nisv", win), nD, "up", 0.05)["power"]
        out[lb] = row
    return out


# =============================================================================================== D. report writer
FORBIDDEN = ("independent replication", "independent validation", "pre-registered", "preregistered", "confirmed", "mechanism verified", "mechanism has been verified",
             "quantitative evidence of agreement", "validation")        # [7 item 7] checked on the final text by check_wording(); the report avoids them by construction


def check_wording(text):
    """[7 item 7] banned phrases (case-insensitive) found in the report text.  'validation' is avoided altogether (the design's 'validation group' is called the false-alarm check group)."""
    low = text.lower()
    return [w for w in FORBIDDEN if w in low]


def fmt(x, d=3, signed=False):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "n/a"
    try:
        return f"{x:+.{d}f}" if signed else f"{x:.{d}f}"
    except (TypeError, ValueError):
        return str(x)


def fci(ci, d=3, signed=False):
    if ci is None or ci[0] is None or not np.isfinite(ci[0]) or not np.isfinite(ci[1]):
        return "n/a"
    return f"[{fmt(ci[0], d, signed)}, {fmt(ci[1], d, signed)}]"


def fpow(p, ci=None, ub=None):
    s = fmt(p, 2)
    if ci is not None and np.isfinite(ci[0]):
        s += f" [{ci[0]:.2f}, {ci[1]:.2f}]"
    if ub is not None and np.isfinite(ub):
        s += f" ub95 {ub:.2f}"
    return s


def yn(b):
    return "n/a" if b is None else ("yes" if b else "no")


def table(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return out


def render_report(res, run_dir=""):
    """Markdown report.  Every pre-registered analysis appears whatever its outcome (design s7 item 3)."""
    L = []; W = L.append
    g = res["gates"]; hyp = res.get("hyp", {}); P = res.get("P", {}); r1 = res.get("run1") or {}
    W("# R2 analysis report (generated by scripts/r2_analyze.py; every verdict is computed by src/coast/r2_analysis.py)"); W("")
    W(f"output directory: `{run_dir}`; bootstrap replicates B = {res['B']} (registered: {R.BOOT_B}); registered seed sets used: **{res['registered']}**"
      + ("" if res["registered"] else "  **(NOT THE REGISTERED CONFIGURATION: test run, bootstrap B differs from the registered 10,000, or V1 not checked; no verdict below is a result of R2)**"))
    if res.get("run1_missing"):
        W(""); W("**run 1 columns are missing: the run-1 directory was not found, so the side-by-side columns are empty (design s7 item 1 requires them).**"); W("")
    W("**What R2 is and is not.** The rules were written before any R2 output existed but AFTER run 1 had been seen (design s1.2; rules changed after the pre-freeze reviews are listed there). "
      "R2 uses the same trajectories, noise pool, window starts and donor-date rule as run 1; only the random realisations are new. It is a robustness check against the random realisation, "
      "not an independent check of the findings, and the constants 0.4, +-0.2, 0.1 sigma_ref, 0.05 are conventions chosen by the author.")
    W(""); W(f"**Overall: {res['verdict_overall']}**"); W("")
    # ---- gates
    W("## 1. Validity gates (computed before any hypothesis)"); W("")
    rows = [["V0 completeness", "PASS" if g["V0"]["ok"] else "INCOMPLETE", f"fault worlds expected {g['V0']['n_fault_expected']}, baseline-only worlds expected {g['V0']['n_base_expected']}, missing worlds {len(g['V0']['missing_worlds'])}, missing cells {g['V0']['n_missing_cells']}"],
            ["V1 freeze / regression", g["V1"]["status"], g["V1"].get("detail", "") + " (freeze, manifest and regression are checked by r2_run.py at start; the analysis only re-hashes the output manifest)"]]
    if "V2" in g:
        v2 = g["V2"]; rows.append(["V2 series self-consistency", ("PASS" if v2["ok"] else ("NOT AVAILABLE" if not v2["available"] else "FAIL")),
                                   f"{v2['n_checked']} runs checked, {v2['n_fail']} failing ({v2.get('n_missing_series', 0)} cal cells without a series); max relative diff of window means {fmt(v2['max_rel_mean'], 2)}; of position NIS rows {fmt(v2['max_rel_nispos'], 2)}; of speed NIS rows {fmt(v2.get('max_rel_nisvel'), 2)} (limits 1e-6 / 1e-5 / 1e-5); "
                                   + f"rho checked in {v2['n_rho_checked']} runs, max relative diff {fmt(v2['max_rel_rho'], 2)} (limit 1e-5), {v2.get('n_rho_missing', 0)} cells without rho"])
    if "V3" in g:
        v3 = g["V3"]; rows.append(["V3 baseline health", "PASS" if v3["ok"] else "FAIL", f"{v3['n_runs']} fault-free cal runs; T=30 coverage {fmt(v3['cov30'])} (limits 0.70-0.99); mean NIS {fmt(v3['nis'])} (0.3-3.0); init pass rate {fmt(v3['init_rate'])} (0.95-1.00)"])
    if "V5" in g:
        v5 = g["V5"]; rows.append(["V5 positive controls", "PASS" if v5["ok"] else "FAIL", f"d lower bound > 0.2 for R x1.5/x2.5/x4, lever 8/16 m: {yn(v5['d_ok'])} ({', '.join(f'{k} {fmt(v)}' for k, v in v5['d_lower'].items())}); detector a power >= 0.8 for R x1.5, x4: {yn(v5['a_ok'])} ({', '.join(f'{k} {fmt(v, 2)}' for k, v in v5['a_power'].items())})"])
    rows.insert(4 if "V3" in g else len(rows), ["V4 false alarms", "see table", "per detector and window below (band 0.02-0.10 on the false-alarm check group)"])
    if res.get("V6"):
        rows.append(["V6 donor-date effect (descriptive)", "does not block", "; ".join(f"{lb}: donor F({v['donor']['df1']},{v['donor']['df2']}) = {fmt(v['donor']['F'], 2)} p = {fmt(v['donor']['p'], 3)}; seed F = {fmt(v['seed']['F'], 2)} p = {fmt(v['seed']['p'], 3)} (n = {v['n']})" for lb, v in res["V6"].items())])
    L += table(["gate", "status", "detail"], rows); W("")
    if res["verdict_overall"] != "ANALYSED":
        if g["V0"]["missing_worlds"]:
            W("Missing worlds (first 20): " + ", ".join(f"{d}/s{s}" for d, s in g["V0"]["missing_worlds"][:20])); W("")
        inc = (res.get("load_meta") or {}).get("incomplete") or {}
        if inc:
            W("Worlds present but not complete (a world counts only with a .done whose three files match it): " + "; ".join(f"{k}: {v}" for k, v in list(inc.items())[:10])); W("")
        if (res.get("load_meta") or {}).get("error_files"):
            W("Error files from the simulation side: " + ", ".join(res["load_meta"]["error_files"][:20])); W("")
        if res["verdict_overall"] == "INCOMPLETE":
            W("No hypothesis is evaluated.  Only the same program with the same manifest may be used to complete missing worlds (design 6.1 V0).")
        else:
            W(f"No hypothesis is evaluated: {res['verdict_overall']}.")
        return "\n".join(L) + "\n"
    if not g["V2"]["ok"]:
        W("**V2 not passed / not available: every analysis that comes from the stored series is INVALID and was not computed (design 5.8 item 5): sequence detectors (4.3), X1 (4.4) and its monitoring-segment versions, the speed-NIS detectors d and d-u (4.5), X2 / J (4.6), the mechanism and error-growth section (5), hence H4, H5, H6, H7 and P7.  H1-H3, H8, H9, P1-P6, P8, P9, the effect sizes and detectors a and b use stats_win and are unaffected.**"); W("")
    # ---- headline
    W("## 2. Verdicts at a glance"); W("")
    rows = []
    h2 = hyp["H2"]
    rows.append(["H1", "20 harm hypotheses re-done (Holm m = 20)", f"{hyp['H1']['n_reproduced']} of {hyp['H1']['of']} run-1-rejected hypotheses rejected again", hyp["H1"]["verdict"]])
    rows.append(["H2", "four-class headline", f"levels satisfying all three conditions: {h2['n_HI']} of 7; families satisfying the rule: {', '.join(h2['confirmed']) or 'none'}", h2["verdict"] + ("" if h2["headline"] else "; summary, introduction and conclusion may not keep 'four classes' and are rewritten as the list of the families and levels that satisfy the rule")])
    rows.append(["H3", "paired detector b classification (12 levels)", f"{hyp['H3']['n_same']} of {hyp['H3']['of']} on the same side of 0.4 as run 1", hyp["H3"]["verdict"]])
    rows.append(["H4", "sequence detectors on the H2 levels", f"n_seq = {hyp['H4'].get('n_seq')}; levels not judged: {hyp['H4'].get('not_judged')}", hyp["H4"]["verdict"]])
    rows.append(["H5", "velocity rule re-run (post hoc rule of run 1)", f"{hyp['H5'].get('n_same')} of {hyp['H5'].get('of')} on the same side", hyp["H5"]["verdict"]])
    h6 = hyp["H6"]
    rows.append(["H6", "one-step mechanism, on the books", f"|M*| = {h6.get('n_mstar')}, Pred-2 agreement {fmt(h6.get('frac'), 2)}; M-R {h6.get('mr_n')} of 4", (f"M*: {h6['mstar_verdict']}; M-R: {h6['mr_verdict']}" if "mstar_verdict" in h6 else h6["verdict"])])
    rows.append(["H7", "error growth with outage length", "curves in section 8", hyp["H7"]["verdict"]])
    rows.append(["H8", "'R too large makes position NIS blunter'", f"votes: against {hyp['H8']['n_neg']}, for {hyp['H8']['n_pos']}", hyp["H8"]["verdict"]])
    rows.append(["H9", "R shrunk to rv = 0.55 (exploratory)", f"votes: more sensitive {hyp['H9']['n_pos']}, blunter {hyp['H9']['n_neg']}", hyp["H9"]["verdict"]])
    L += table(["id", "statement", "statistic", "verdict"], rows); W("")
    rows = [[k, P[k].get("verdict", "")] for k in ("P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9")]
    L += table(["run-1 finding", "re-run result (a re-run on the same trajectories, noise pool and donor structure; not counted as 'N findings reproduced')"], rows); W("")
    W("Items that pass almost by construction (H1, H3, P1-P5, P8, P9, H6 M1/M3/M4 and M-R) may only be written as 'the numbers did not change with the new random realisation', never as evidence strength (design s7 item 6).")
    W("")
    # ---- H1
    W("## 3. H1: the 20 harm hypotheses (Delta_T <= -0.10, one-sided t over drive means, Holm m = 20)"); W("")
    rows = []
    for t in hyp["H1"]["tests"]:
        mark = "run-1 rejected" if (t["label"], t["T"]) in R.H1_RUN1_REJECTED else ""
        rows.append([t["label"], t["T"], fmt(t["mean"], 3, True), fmt(t["se"]), fmt(t["t"], 2), fmt(t["p"], 4), fmt(t["p_holm"], 4), "rejected" if t["reject"] else "not rejected", fci(t.get("ci_donor"), 2, True), mark])
    L += table(["level", "T", "mean Delta", "se", "t", "p", "Holm p", "result", "donor-date cluster 95 % interval", "run 1"], rows); W("")
    W(f"Reproduced: {hyp['H1']['verdict']}; lost: {hyp['H1']['lost']}; newly rejected (not a failure): {hyp['H1']['newly_rejected']}"); W("")
    # ---- H2
    W("## 4. H2: the four classes (seven levels, T = 30 s)"); W("")
    rows = []
    for lb in R.H2_LEVELS:
        v = h2["levels"][lb]; r = r1.get(lb, {})
        rows.append([lb, fmt(v["delta30"], 3, True), fmt(v["p_holm"], 4), yn(v["i"]), f"{fmt(v['d'], 3, True)} {fci(v['d_ci'], 3, True)}", yn(v["ii"]), fmt(v["d_D2"], 3, True),
                     fmt(v["ub_a"], 2), fmt(v["ub_a10"], 2), "not judged" if v["iii"] is None else yn(v["iii"]), v["state"], fmt(r.get("d30"), 3, True), fmt(r.get("d"), 3, True)])
    L += table(["level", "Delta_30", "Holm p (m=7)", "(i) harm", "d (D1) [95 %]", "(ii) small", "d (D2)", "a: ub95", "a nominal-10 %: ub95", "(iii) invisible", "level state", "run 1 Delta_30", "run 1 d"], rows); W("")
    W("(ii) and (iii) use the same statistic; (ii) holding makes (iii) almost certain, so they are not two independent findings. D1 'small' is relative to run-to-run variation of an observer who does not know the noise day (the donor date explains most of that variation); under D2 the same shifts can exceed 0.2.")
    W(f"Family status: {h2['family_status']}.  Headline: {h2['headline_state']}.")
    if h2["headline_state"] == "DOES NOT HOLD":
        W("**The four-class headline does not hold (a level's rule is not met).  Per the author's approval of the freeze, summary, introduction and conclusion are rewritten as the list of the families and levels that satisfy the rule; the rule itself is not revisited.**")
    elif h2["headline_state"] == "NOT ESTABLISHED":
        W("**'Four classes' cannot be judged by this experiment because the validity gates of the detection thresholds (V4) or the positive controls (V5) were not passed; this is not a negative result.  'Four classes' may not be kept and may not be written as 'does not hold'.  Levels that satisfy the rule: " + (", ".join(lb for lb in R.H2_LEVELS if h2["levels"][lb]["HI"]) or "none") + ".**")
    W("")
    # ---- effect sizes
    W("## 5. Effect sizes d (design 3): all levels, three denominators; R = cal, gate on"); W("")
    W("d = N / sigma_ref with N = mean over drives of the paired world-level change of the run-mean position NIS (window init, bias for the bias-drift class), sigma_ref = SD of the run-mean NIS of fault-free runs of the calibration group. "
      "D1: all noise days mixed. D2: within donor date. D3: share of worlds with the same sign, and dz = mean / SD of the paired differences. Run 1 columns: same functions on the run-1 cells (sigma_ref from run 1's 6 baseline-only seeds).")
    W("")
    rows = []
    for lb in R.LEVEL_ORDER:
        e = res["d"]["cal"].get(lb)
        if e is None:
            continue
        r = r1.get(lb, {})
        rows.append([lb, e["window"], e["n_worlds"], e["n_failed"], fmt(e["N"], 3, True), f"{fmt(e['sigma_D1'])} (all runs {fmt(e['sigma_all'])})", f"{fmt(e['d_D1'], 3, True)} {fci(e.get('ci_D1'), 3, True)}", "small" if e.get("small_D1") else "not small",
                     f"{fmt(e['d_D2'], 3, True)} {fci(e.get('ci_D2'), 3, True)}", "small" if e.get("small_D2") else "not small", f"{fmt(e['D3']['p_same'], 2)} / {fmt(e['D3']['dz'], 2, True)}",
                     fci(e.get("ci_D1_donor"), 3, True), fmt(r.get("dNIS"), 3, True), fmt(r.get("d"), 3, True)])
    L += table(["level", "win", "worlds", "init failed", "dNIS", "sigma D1 (sensitivity: sigma_ref(all))", "d D1 [95 %]", "D1", "d D2 [95 %]", "D2", "D3 p_same / dz", "d D1 donor-date interval", "run 1 dNIS", "run 1 d"], rows); W("")
    inv = {lb: (e.get("n_invalid_D1", 0), e.get("n_invalid_D2", 0), e.get("n_invalid_donor", 0)) for lb, e in res["d"]["cal"].items()}
    W(f"Bootstrap replicates without a defined d (zero denominator / empty cluster; D1, D2, donor-date): total {sum(a for a, _, _ in inv.values())}, {sum(b for _, b, _ in inv.values())}, {sum(c for _, _, c in inv.values())}; levels with any: {[lb for lb, v in inv.items() if any(v)] or 'none'}."); W("")
    W("### Table T-R: R settings side by side (cal | cons | R* | rfix)"); W("")
    rows = []
    for lb in R.TABLE_TR_LEVELS:
        row = [lb]
        for st in ("cal", "cons", "rstar", "rfix"):
            e = res["d"].get(st, {}).get(lb)
            if e is None:
                row.append("-"); continue
            nm = "dL" if st == "rstar" else "dNIS"
            dc = res["dcov"][st].get(lb, {}).get(30, {}).get("mean"); dc10 = res["dcov"][st].get(lb, {}).get(10, {}).get("mean")
            ea = res["det"].get("a", {}).get(lb, {}) if st == "cal" else {}; eb = res["det"].get("b", {}).get(lb, {}) if st == "cal" else {}
            pa, pb = ea.get("power"), eb.get("power")
            ds_ = res.get("det_set", {}).get(st, {}).get(lb)
            if st == "cal" and ea:                                  # [3.7, 13 #15] every setting reports its own V4 verdict and check-group false-alarm rate next to a and b
                ds_ = dict(a=pa, b=pb, v4_a=ea.get("v4"), v4_b=eb.get("v4"), fa_a=ea.get("fa"), fa_b=eb.get("fa"))
            v4s_ = (lambda d: f"; a {fmt(d['a'], 2)} (V4 {'pass' if d['v4_a'] else 'FAIL'}, fa {fmt(d['fa_a'], 3)}); b {fmt(d['b'], 2)} (V4 {'pass' if d['v4_b'] else 'FAIL'}, fa {fmt(d['fa_b'], 3)})")
            row.append(f"base NIS {fmt(e['base_nis_mean'], 2)} ({fmt(e['base_nis_sd'], 2)})" + (f"; SD of L {fmt(e['base_sd_cal'], 3)}" if st == "rstar" else "") + f"; {nm} {fmt(e['N'], 3, True)}; d {fmt(e['d_D1'], 2, True)} {fci(e.get('ci_D1'), 2, True)}; D10 {fmt(dc10, 3, True)}; D30 {fmt(dc, 3, True)}"
                       + (v4s_(ds_) if ds_ else "; a -, b -") + (f"; L power {fmt(res.get('L', {}).get(lb, {}).get('power'), 2)}" if st == "rstar" else "") + (f"; R*/R median {fmt(e['rv_median'], 3)}" if st == "rstar" else ""))
        rows.append(row)
    L += table(["level", "cal", "cons", "R* (statistic L = log R*/R)", "rfix (rv = 0.55)"], rows); W("")
    W("run 1 (baseline-only worlds): cal 1.265 (0.310), cons 0.354 (0.088), R* 1.993 (0.024).  Positive controls (d, D1 lower bound): " + ", ".join(f"{lb} {fmt(res['d']['cal'][lb]['ci_D1'][0], 2)}" for lb in R.POS_CONTROL_D if lb in res["d"]["cal"])); W("")
    W("### Delta_T (coverage change) by level; R = cal"); W("")
    rows = []
    for lb in R.LEVEL_ORDER:
        c = res["dcov"]["cal"].get(lb)
        if c is None:
            continue
        r = r1.get(lb, {})
        rows.append([lb, f"{fmt(c[10]['mean'], 3, True)} {fci(c[10]['ci'], 2, True)}", f"{fmt(c[30]['mean'], 3, True)} {fci(c[30]['ci'], 2, True)}", fci(c[30]["ci_donor"], 2, True), f"{fmt(c[60]['mean'], 3, True)}", fmt(r.get("d10"), 3, True), fmt(r.get("d30"), 3, True)])
    L += table(["level", "Delta_10 [95 %]", "Delta_30 [95 %]", "Delta_30 donor-date interval", "Delta_60", "run 1 Delta_10", "run 1 Delta_30"], rows); W("")
    # ---- detectors
    W("## 6. Detectors (design 4)"); W("")
    W("### 6.1 V4: false-alarm rate on the false-alarm check group (thresholds from the calibration group only)"); W("")
    rows = []
    for k in sorted(res["v4"]):
        v = res["v4"][k]
        rows.append([k, fmt(v["fa"], 3), v.get("n_val"), "pass" if v["ok"] else "FAIL (threshold not valid: power reported but not used for any verdict)"])
    L += table(["detector | window", "false-alarm rate", "n runs", "V4 (0.02-0.10)"], rows); W("")
    if res.get("v4_reverse"):
        W("Robustness (not a gate): thresholds from the check group, false-alarm rate on the calibration group: " + "; ".join(f"{k} {fmt(v['fa'], 3)} ({'in band' if v['ok'] else 'outside band'})" for k, v in sorted(res["v4_reverse"].items()))); W("")
    if res.get("fa_per_drive"):
        W("Per-drive one-sided false-alarm rate of the speed detectors (check group; run 1 had the false alarms concentrated in four heavy-tailed drives):"); W("")
        drs = sorted(set().union(*[set(v) for v in res["fa_per_drive"].values()]))
        L += table(["drive"] + [f"{k} (init window)" for k in res["fa_per_drive"]], [[d] + [fmt(res["fa_per_drive"][k].get(d), 3) for k in res["fa_per_drive"]] for d in drs]); W("")
    W("### 6.2 Detection power by level: a (unpaired run-mean NIS, two-sided 2.5/97.5 %), b (paired, seed-pair thresholds), d (velocity NIS paired, one-sided), d-u (velocity NIS unpaired one-sided); point [95 % interval, thresholds re-calibrated on every resample] and one-sided 95 % upper bound")
    W("")
    rows = []
    for lb in R.LEVEL_ORDER:
        if lb not in res["det"].get("a", {}):
            continue
        def cell(k):
            e = res["det"].get(k, {}).get(lb)
            return "-" if e is None else fpow(e["power"], e.get("ci"), e.get("ub95"))
        r = r1.get(lb, {})
        rows.append([lb, cell("a"), cell("a10"), cell("a_all"), cell("b"), cell("b_r1"), cell("d"), cell("d_r1"), cell("du"), fmt(r.get("a_abs12"), 2), fmt(r.get("b12"), 2), fmt(r.get("d12"), 2), fmt(r.get("du6"), 2)])
    L += table(["level", "a", "a nominal 10 %", "a (all fault-free runs; sensitivity, cannot be checked)", "b", "b run-1 recipe (12 seeds)", "d", "d run-1 recipe", "d-u", "run 1 a (204 runs)", "run 1 b (12 seeds)", "run 1 d (12 seeds)", "run 1 d-u (6 seeds)"], rows); W("")
    W("The paired detector b is not an online check (it needs a same-world fault-free twin run); the unpaired a is the closest to a fixed-threshold check. An unpaired speed-NIS check (d-u) is on-line feasible and must be reported next to 'position NIS cannot see it': the headline may only say position NIS does not see these faults, not that the filter's own checks do not.")
    W("")
    W("### 6.3 other single-run detectors (point power; thresholds from the calibration group; V4 flag in 6.1): one-sided a, paired b on the along-track mean and on the NIS-speed correlation (design 4.2), 2-sided d, 2-sided d-u, J^EN and J^full run means"); W("")
    rows = []
    for lb in R.LEVEL_ORDER:
        if lb not in res["det"].get("a", {}):
            continue
        g_ = lambda k: fmt(res["det"].get(k, {}).get(lb, {}).get("power"), 2)
        rows.append([lb, g_("a_up"), g_("a_dn"), g_("b_along"), g_("b_corr"), g_("d2"), g_("du2"), g_("j_en"), g_("j_full")])
    L += table(["level", "a up", "a down", "b along-track mean", "b NIS-speed correlation", "d 2-sided", "d-u 2-sided", "J^EN mean", "J^full mean"], rows); W("")
    if res.get("seq"):
        W("### 6.4 Sequence detectors (design 4.3); unpaired; parameters from the calibration group; main parameters kappa = 0.02 sigma0, N = 60"); W("")
        main = {"c1 (CUSUM up, pos NIS)": f"c1|{R.KAPPA_MAIN:g}|pos", "c2 (CUSUM down)": f"c2|{R.KAPPA_MAIN:g}|pos", "c3 (window max N=60)": f"c3|{R.WIN_MAIN}|pos", "c3 down (window min)": f"c3dn|{R.WIN_MAIN}|pos",
                "c1-d (date reference)": f"c1d|{R.KAPPA_MAIN:g}|pos", "c3-d (date reference)": f"c3d|{R.WIN_MAIN}|pos", "c1-v (speed NIS)": f"c1|{R.KAPPA_MAIN:g}|vel", "c1-pv (pos+vel)": f"c1|{R.KAPPA_MAIN:g}|pv",
                "c3-v": f"c3|{R.WIN_MAIN}|vel", "c3-pv": f"c3|{R.WIN_MAIN}|pv", "J^EN window max": f"c3|{R.WIN_MAIN}|jen", "J^full window max": f"c3|{R.WIN_MAIN}|jfull"}
        rows = []
        for lb in R.LEVEL_ORDER:
            if lb not in res["det"].get("a", {}):
                continue
            rows.append([lb] + [fmt(res["seq"].get(k, {}).get(lb, {}).get("power"), 2) for k in main.values()])
        L += table(["level"] + list(main), rows); W("")
        rows = []
        for nm, k in main.items():
            for w in ("init", "bias"):
                v = res["v4"].get(f"{k}|{w}")
                if v:
                    rows.append([nm, w, fmt(v["fa"], 3), "pass" if v["ok"] else "FAIL"])
        L += table(["statistic", "window", "false-alarm rate (check group)", "V4"], rows); W("")
        exc = {lb: res["seq"].get(f"c3|{R.WIN_GRID[-1]}|pos", {}).get(lb, {}).get("n_excluded") for lb in R.H2_LEVELS}
        W(f"Runs excluded because they have fewer than N updates in the window (N = 300): {exc}."); W("")
        W("Grid (kappa x N) on the seven H2 levels: point powers; the grid is exploratory, the maximum over the grid must not be quoted as a result (design 6.5).")
        W("")
        grid_keys = [f"c1|{c:g}|pos" for c in R.KAPPA_GRID] + [f"c2|{c:g}|pos" for c in R.KAPPA_GRID] + [f"c3|{N}|pos" for N in R.WIN_GRID] + [f"c3dn|{N}|pos" for N in R.WIN_GRID]
        rows = []
        for lb in R.H2_LEVELS:
            rows.append([lb] + [fmt(res["seq"].get(k, {}).get(lb, {}).get("power"), 2) for k in grid_keys])
        L += table(["level"] + [k.replace("|pos", "") for k in grid_keys], rows); W("")
        W("c0 (Tanil-style chi-square(2k) 95th percentile, descriptive, share of runs): " + "; ".join(f"{lb}: end {fmt(v['c0|end'], 2)}, any {fmt(v['c0|any'], 2)}" for lb, v in res.get("c0", {}).items())); W("")
        h4 = hyp["H4"]
        W(f"**H4: {h4['verdict']}**  (n_seq = {h4.get('n_seq')}; levels not judged: {h4.get('not_judged')}; V4 of c1 / c3 by window: {h4.get('v4')}).")
        fa_ = h4.get("either_fa") or {}
        W("c1 and c3 are two statistics on the same runs: the combined false-alarm rate (either exceeds its threshold) can reach about 10 % (design 4.3); measured on the check group: " + "; ".join(f"window {w} {fmt(v['rate'], 3)} (n = {v['n']})" for w, v in fa_.items()) + ".")
        W("Reading that must accompany every H4 outcome of 'not detected': these faults exist throughout the monitoring window, there is no fault-free segment in the run to serve as reference, so this is not a test of change-point detection; "
          "a CUSUM with a pooled reference acts as a level test of the run mean against the population mean.")
        W("")
    # ---- b0
    b0 = res.get("b0", {})
    if b0.get("available"):
        W("### 6.5 b0 / X3: same-world perturbation band (delay 1 ms), descriptive"); W("")
        W("Band: " + "; ".join(f"window {w}: mean {fmt(v['mean'], 4, True)}, SD {fmt(v['sd'], 4)}, [{fmt(v['lo'], 4, True)}, {fmt(v['hi'], 4, True)}] (n = {v['n']})" for w, v in b0["band"].items()))
        W("Share of worlds outside the 1 ms perturbation band (an oracle with a same-world fault-free twin; not detection power, not compared with 0.4): " + "; ".join(f"{lb} {fmt(v, 2)}" for lb, v in b0["share"].items())); W("")
    # ---- X1
    x1 = res.get("x1", {})
    if x1.get("available"):
        W("## 7. X1 (exploratory): bias drift that starts inside the window (biasdrift_late), reference segment inside the run"); W("")
        main = f"{R.KAPPA_MAIN:g}"
        rows = []
        for stat in (f"c4a|{main}|pos", "c4b|pos", f"c4a|{main}|vel", "c4b|vel"):
            v = x1["v4"][stat]
            rows.append([stat, fmt(v["fa"], 3), "pass" if v["ok"] else "FAIL", fmt(x1["power"].get((stat, "biasdrift_late:6")), 2), fmt(x1["power"].get((stat, "biasdrift_late:16")), 2),
                         x1["n_excluded"].get((stat, "biasdrift_late:16"))])
        L += table(["statistic", "check-group false alarms", "V4", "power k=6", "power k=16", "runs excluded (reference < 120 updates / no t0), k=16"], rows); W("")
        W("Comparison on the same runs: " + "; ".join(f"{k} {lb.split(':')[1]}: {fmt(v, 2)}" for (k, lb), v in x1["compare"].items()) + "  (a = unpaired position NIS run mean, d-u = unpaired speed NIS run mean)")
        W("Coverage change of biasdrift_late using only forks inside the effective window (t >= 860 s): " + "; ".join(f"{lb}: Delta_10 {fmt(v[10], 3, True)}, Delta_30 {fmt(v[30], 3, True)}" for lb, v in x1.get("cov_eff", {}).items()))
        lm = res.get("late_monitoring") or {}
        if lm:
            W("Monitoring-segment versions (t >= t0 + 860 s; description; thresholds from the calibration group in the bias window): " + "; ".join(f"{lb}: " + ", ".join(f"{k} {fmt(v['power'], 2)}" for k, v in row.items()) for lb, row in lm.items()) + ". (The paired d compares the monitoring segment with the baseline's bias window, which starts at t0 + 360 s: two window lengths, descriptive only.)")
        W(f"Validity gate (c4a speed version, k=16, power >= 0.8): {yn(x1['gate_ok'])}; position statistics that passed V4 (only these count): {x1['v4_pos_stats_ok'] or 'none'}.  **X1 reading: {x1['verdict']}**"); W("")
    # ---- mechanism
    W("## 8. Mechanism on the books (design 5) and error growth"); W("")
    mech = res.get("mech", {})
    if mech.get("available"):
        W(f"rho0 = {fmt(mech['rho0'], 4)} (calibration-group cal baseline), D = (1 + rho0) tr(R_p)/2 = {fmt(mech['D'], 3)} m^2 (tr(R_p)_EN at rv = 1: {fmt(mech['trR_cal'], 5)} m^2, read from the runs) per NIS unit (run-1 planning values: rho 0.0919, D 1.846).  tol = max(0.1 sigma_ref, 0.25 |obs|); 'agree' means the 95 % drive-cluster interval of (pred - obs) lies inside +-tol.")
        W("Pred-1 = mean change of the squared one-second prediction error (measurement frame) / D; Pred-2 adds the change of S; Pred-R is the only prediction that needs rho0 alone (rscale levels). The prediction is an accounting identity plus measured quantities: it is not predicted independently of the data and must not be written as 'the mechanism predicted dNIS'.")
        W("")
        rows = []
        for lb in R.GRID_LEVELS:
            v = mech["level"].get(lb)
            if v is None:
                continue
            ag = lambda k: (("agree" if v[k]["agree"] else "no") + f" ({'floor' if v[k]['kind'] == 'floor' else 'prop'})") if k in v else "-"
            rows.append([lb, fmt(v["obs"], 3, True), fmt(v["tol"], 3), f"{fmt(v['pred1']['diff'] + v['obs'], 3, True)}", ag("pred1"), f"{fmt(v['pred2']['diff'] + v['obs'], 3, True)}", ag("pred2"), ag("zero"),
                         (fmt(v["predR"]["diff"] + v["obs"], 3, True) + " " + ag("predR")) if "predR" in v else "-",
                         f"{fmt(v['decomp']['t_e2'], 3, True)} / {fmt(v['decomp']['t_noise'], 3, True)} / {fmt(v['decomp']['t_cross'], 3, True)} = {fmt(v['decomp']['sum'], 3, True)}"])
        L += table(["level", "obs dNIS", "tol", "Pred-1", "Pred-1 vs obs", "Pred-2", "Pred-2 vs obs", "zero prediction", "Pred-R", "decomposition: e^2 / noise / cross = total"], rows); W("")
        s = mech.get("sets", {})
        W(f"Descriptive counts (not judged): M1 (Pred-1 agrees in the fit group) {s['M1']['n']}/{s['M1']['of']}; M3 (Pred-1 fails in the fail group) {s['M3']['n']}/{s['M3']['of']}; M4 (Pred-2 fails in its fail group) {s['M4']['n']}/{s['M4']['of']}; M2 (Pred-2 agrees in its 19-level fit group) {s['M2']['n']}/{s['M2']['of']}. "
          f"Agreements of the 'floor' type (|obs| < 0.4 sigma_ref, only says the prediction is also small): {mech['kinds']['floor']}; 'proportional' type: {mech['kinds']['proportional']}.")
        h6 = hyp["H6"]
        W(f"**H6 M***: levels of the Pred-2 fit group where the zero prediction does NOT agree = {h6['mstar']} ({h6['n_mstar']}); Pred-2 agreement within M* = {fmt(h6['frac'], 2)} -> {h6['mstar_verdict']}.  **M-R**: {h6['mr_n']} of 4 rscale levels as registered -> {h6['mr_verdict']}.")
        W("Maximum wording: 'for faults acting on the prediction side, the fault raises the mean-square one-second prediction error by X m^2, small against the innovation variance tr(S); that converts to Y NIS units, in line with the measured Z; the same fault gives W m^2 after 30 s'. Never 'the mechanism is verified'.")
        for nm, sc in (("Pred-2", mech.get("scatter")), ("Pred-1", mech.get("scatter_pred1"))):
            if sc:
                W(f"{nm} vs obs over {sc['n_levels']} levels: Spearman {fmt(sc['spearman'], 2, True)} {fci(sc.get('spearman_ci'), 2, True)}; regression of asinh(obs/0.03) on asinh(pred/0.03): slope {fmt(sc['slope'], 2)} {fci(sc.get('slope_ci'), 2)}, intercept {fmt(sc['intercept'], 2, True)} {fci(sc.get('intercept_ci'), 2, True)} (descriptive; the scatter plot itself is not drawn by this script)." )
        W("")
        bd = mech.get("baseline_decomp", {})
        if bd:
            W("### Decomposition of the fault-free baseline NIS (X4): mean|n|^2/D, -2 mean(n.e)/D, mean|e|^2/D and their sum (= mean|nu|^2/D) against the baseline NIS"); W("")
            L += table(["group", "runs", "noise", "cross", "pred. error", "sum", "mean|nu|^2/D", "baseline NIS"], [[k, v["n"], fmt(v["noise"], 3, True), fmt(v["cross"], 3, True), fmt(v["e2"], 3, True), fmt(v["sum"], 3, True), fmt(v["nu2"], 3, True), fmt(v["nis"], 3)] for k, v in bd.items()]); W("")
    else:
        W("Mechanism section not available (no series or V2 failed)."); W("")
    fk = res.get("forks", {})
    if fk.get("available"):
        W("### H7 (descriptive, no pass condition): mean over drives of the drive means of Delta err^2(T) (m^2) with its drive-cluster 95 % interval, and the median over drives; matched forks by t_abs; N_T = Delta err^2 / D in NIS units"); W("")
        rows = []
        for lb in R.GRID_LEVELS + ["delay:0.001"]:
            v = fk["level"].get(lb)
            if v is None:
                continue
            rows.append([lb, f"{v['n_match_total']}/{v['n_fork_total']}"] + [f"{fmt(v['T'][T]['mean'], 2, True)} {fci(v['T'][T]['ci'], 1, True)} (med {fmt(v['T'][T]['median'], 2, True)})" for T in R.KEEP_T] + [fmt(v.get("slope"), 2), fmt(v.get("slope_not_estimable"), 2), fci(v.get("slope_ci"), 2)])
        L += table(["level", "matched/forks"] + [f"T={T}" for T in R.KEEP_T] + ["log-slope (T 5-60)", "non-estimable share", "slope 95 %"], rows); W("")
        ie = {lb: v["in_eff"] for lb, v in fk["level"].items() if "in_eff" in v}
        if ie:
            W("Variant with only the forks inside the fault-effective window (in_eff = 1; bias-drift classes), mean over drives of Delta err^2(T), m^2: " + "; ".join(f"{lb} ({v['n_match_total']} forks): " + ", ".join(f"T{T} {fmt(v['mean'][T], 2, True)}" for T in (1, 10, 30, 60)) for lb, v in ie.items())); W("")
        if fk.get("D"):
            rows = [[lb] + [fmt(fk["level"][lb]["T"][T].get("N_T"), 3, True) for T in R.KEEP_T] for lb in R.GRID_LEVELS if lb in fk["level"]]
            L += table(["level"] + [f"N_T T={T}" for T in R.KEEP_T], rows); W("")
        if fk.get("ratio_q"):
            W("Q class: reported covariance relative to actual error, mean trP_T / err_T^2 (fault runs; 'base' = fault-free calibration group): " + "; ".join(f"{lb}: " + ", ".join(f"T{T} {fmt(v[T], 2)}" for T in (10, 30, 60)) for lb, v in fk["ratio_q"].items())); W("")
        if mech.get("available"):
            W("One-second consistency check (the fork error at T = 1 s and the series prediction error e_k are two estimates of the same quantity): Delta err^2(T = 1 s) from forks vs Delta of the series mean |e|^2, m^2: "
              + "; ".join(f"{lb}: {fmt(fk['level'][lb]['T'][1]['mean'], 3, True)} vs {fmt(mech['level'][lb]['decomp']['de2'], 3, True)}" for lb in R.H2_LEVELS if lb in fk["level"] and lb in mech["level"])); W("")
        W("The wording 'harm depends on outage length' may only cite these curves; it must not be written as 'established' (design H7). The position-level-error statement of section 4.2 is judged by P5 only."); W("")
    # ---- H3, H5, H8, H9
    W("## 9. Run-1 re-runs and exploratory votes"); W("")
    W("### H3: detector b, Table 4 levels"); W("")
    L += table(["level", "run 1", "R2 (b, 16-seed thresholds)", "same side", "R2 (b, run-1 recipe 12 seeds)"], [[lb, fmt(R.H3_RUN1[lb], 2), fmt(hyp["H3"]["power_r2"][lb], 2), yn(hyp["H3"]["per"][lb]), fmt(hyp["H3"]["power_b_recipe"].get(lb), 2)] for lb in R.H3_RUN1]); W("")
    W(f"{hyp['H3']['n_same']} of {hyp['H3']['of']}: **{hyp['H3']['verdict']}**."); W("")
    if "power_r2" in hyp["H5"]:
        W("### H5: speed-NIS rule re-run (this is a re-run of a post hoc rule of run 1, not a test of an independent hypothesis)"); W("")
        L += table(["level", "run 1 (6-seed thresholds)", "R2 d (16 seeds)", "same side", "R2 d (12-seed recipe)", "R2 d-u (unpaired)"],
                   [[lb, fmt(R.H5_RUN1[lb], 2), fmt(hyp["H5"]["power_r2"][lb], 2), yn(hyp["H5"]["per"][lb]), fmt(hyp["H5"]["power_d_recipe"].get(lb), 2), fmt(hyp["H5"]["power_du"].get(lb), 2)] for lb in R.H5_RUN1]); W("")
    W(f"**H5: {hyp['H5']['verdict']}**" + (f" ({hyp['H5']['n_same']} of {hyp['H5']['of']})" if "n_same" in hyp["H5"] else "")); W("")
    for nm, key, lvls, ttl in (("H8", "H8", R.H8_LEVELS, "d_cons - d_cal (R four times larger)"), ("H9", "H9", R.H2_LEVELS, "d_rfix - d_cal (rv = 0.55: position and speed R both shrunk; NOT 'R equal to the noise')")):
        W(f"### {nm}: {ttl}"); W("")
        h = hyp[key]
        L += table(["level", "d(other)", "d(cal)", "delta d [95 %]", "vote"], [[lb, fmt(h["detail"].get(lb, {}).get("d_other"), 3, True), fmt(h["detail"].get(lb, {}).get("d_cal"), 3, True),
                                                                              f"{fmt(h['delta_d'][lb][0], 3, True)} {fci(h['delta_d'][lb][1:], 3, True)}" if lb in h["delta_d"] else "n/a", h["per"].get(lb, "n/a")] for lb in lvls]); W("")
        W(f"**{nm}: {h['verdict']}** (positive {h['n_pos']}, negative {h['n_neg']}).  A vote needs |delta d| >= 0.05 and an interval entirely on one side."); W("")
    # ---- P rows
    W("## 10. Run-1 findings P1-P9"); W("")
    rows = []
    desc = {"P1": "four classes harm 30 s coverage", "P2": "paired detection power <= 0.07 (all seven H2 levels < 0.4)", "P3": "R too small is detected (R x1.5, x2.5, x4: a and b >= 0.8)",
            "P4": "registered direction prediction failed (F2, run-1 recipe thresholds)", "P5": "position-level errors harm short outages only", "P6": "classification stability (18 settings)",
            "P7": "speed NIS sees larger faults (= H5)", "P8": "R too large: detected but harmless (R x0.5)", "P9": "fault-free baseline"}
    for k in ("P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9"):
        rows.append([k, desc[k], P[k].get("verdict")])
    L += table(["id", "run-1 finding", "R2 result"], rows); W("")
    f2 = P["P4"]["f2"]
    for nm, v in f2.items():
        W(f"P4 F2 ({nm}): absorbed {v['absorbed']} mean {fmt(v['mean_absorbed'], 3)}; visible {v['visible']} mean {fmt(v['mean_visible'], 3)}; diff {fmt(v['diff'], 3, True)} {fci((v['lo'], v['hi']), 3, True)} over {v['n_drives']} drives (run 1: +0.270 [+0.162, +0.377]).")
    p6 = P["P6"]
    W(f"P6: {p6['n_cases']} cases, {p6['n_stable']} stable, {p6['n_boundary']} boundary (run 1: 76 cases, 48 stable, 28 boundary); of the 15 run-1 stable harmful-and-invisible cases, {p6['n_keep']} are stable harmful-and-invisible again (>= 12 needed).")
    W("")
    # ---- dependence / JP
    jp = res.get("jp", {})
    if jp.get("available"):
        W("## 11. Other descriptive results"); W("")
        W(f"X2 (Joerger-Pervan style, J^EN horizontal-position component and J^full): per-update median J^EN / NIS = {fmt(jp['ratio_median'], 3)} (1/(1+rho0) = {fmt(jp['rho_equiv'], 3)}); correlation of run means J^EN vs NIS {fmt(jp['corr_run_means'], 4)}, J^full vs NIS {fmt(jp['corr_full'], 4)} ({jp['n_runs']} calibration runs). "
          "For one Kalman update r = V S^-1 nu and nu' S^-1 nu = r' V^-1 r + dx' P^-1 dx, so J lacks the state-correction term; J^EN is only approximately related to the stored 2-D NIS.")
        dep = res.get("dependence", {})
        if dep:
            W("Serial dependence of the standardised position innovation (mean over runs): " + "; ".join(f"{lb}: lag-1 {fmt(v['lag1'], 3, True)}, Ljung-Box Q(10) {fmt(v['lb10'], 1)}" for lb, v in dep.items())); W("")
    W("## 12. Reading rules (design 6.5)"); W("")
    W("No threshold, boundary, level list, set or parameter (0.4, +-0.2, 0.1 sigma_ref, 0.05, kappa, N, tolerance band, 80 %) was changed after seeing any R2 output; where R2 and run 1 disagree both numbers are reported; grid maxima, post hoc detectors and post hoc denominators are never used as confirmatory results; a failed gate is never written as a negative result (H4, X1, H2 (iii)).")
    return "\n".join(L) + "\n"


# =============================================================================================== E. main
def analyse_dir(run_dir, nboot=R.BOOT_B, test_cfg=None, run1_dir=None, velnis=None, log=print, run1_boot=2000):
    """Load -> index -> compute_all (-> run-1 columns).  Returns (res, report text)."""
    runs, meta = load_r2(run_dir, log=log)
    cfg = None; drives = None
    if test_cfg:
        cfg = {k: tuple(test_cfg[k]) for k in ("fault", "cal", "val")}; drives = tuple(test_cfg["drives"]) if test_cfg.get("drives") else None
    idx = R.RunIndex(runs, cfg)
    run1_ref = None; run1_missing = bool(run1_dir) and not Path(run1_dir).exists()
    if run1_dir and Path(run1_dir).exists():
        log("run-1 columns ...")
        i1 = R.RunIndex(load_run1(run1_dir, velnis if (velnis and Path(velnis).exists()) else None), RUN1_SEEDS)
        run1_ref = compute_run1_ref(i1, run1_boot, log)
    v1 = v1_from_done(meta)
    om = output_manifest_check(run_dir)
    if om["status"] != "NOT_CHECKED":
        v1 = dict(status=("FAIL" if "FAIL" in (v1["status"], om["status"]) else v1["status"]), detail=v1["detail"] + " | R2_OUTPUT_MANIFEST.json: " + om["detail"])
    res = compute_all(idx, nboot, log, v0_drives=drives, v1=v1, run1_ref=run1_ref)
    res["load_meta"] = {k: v for k, v in meta.items() if k != "dones"}; res["run1_missing"] = run1_missing
    txt = render_report(res, str(run_dir))
    res["wording_violations"] = check_wording(txt)
    return res, txt


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", required=True); ap.add_argument("--out-dir"); ap.add_argument("--nboot", type=int, default=R.BOOT_B)
    ap.add_argument("--run1-dir", default=str(ROOT / "runs/c2_formal_20261025/merged")); ap.add_argument("--no-run1", action="store_true")
    ap.add_argument("--velnis", default=str(ROOT / "runs/c2_velnis_20261031/out/results.jsonl"))
    ap.add_argument("--test-config", help="JSON {fault, cal, val, drives}: replaces the registered seed sets / drive list (tests only; the report says so)")
    a = ap.parse_args(argv)
    out = Path(a.out_dir or a.run_dir); out.mkdir(parents=True, exist_ok=True)
    tc = json.load(open(a.test_config)) if a.test_config else None
    res, txt = analyse_dir(a.run_dir, a.nboot, tc, None if a.no_run1 else a.run1_dir, a.velnis)
    (out / "report_r2.md").write_text(txt)
    (out / "result_r2.json").write_text(json.dumps(R.jsonable(res), indent=1) + "\n")
    print(f"wrote {out / 'report_r2.md'} and {out / 'result_r2.json'}; overall: {res['verdict_overall']}")
    if res["wording_violations"]:
        print("WORDING VIOLATIONS:", res["wording_violations"], file=sys.stderr); return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
