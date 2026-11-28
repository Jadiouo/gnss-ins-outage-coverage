"""Tests of the R2 analysis side (src/coast/r2_analysis.py, scripts/r2_analyze.py), design research/phase3/stage6/R2_DESIGN.md s8.4 item 6.
Three layers (see research/phase3/stage6/R2_IMPL_NOTES_analysis.md):
  1. unit tests on small synthetic arrays with known answers;
  2. the run-1 data (runs/c2_formal_20261025 ...): every quantity of run 1 that can be recomputed is checked against its known value (skipped if the files are absent);
  3. an end-to-end run on a small FAKE R2 output written by the generator at the top of this file (test use only; numbers are synthetic, never real R2 results).
No real R2 output exists when this file is written and none is read."""
import json
import math
import sys
import zlib
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from coast import c2_analysis as an
from coast import r2_analysis as R
import r2_analyze as A

RUN1_DIR = ROOT / "runs/c2_formal_20261025/merged"
VELNIS = ROOT / "runs/c2_velnis_20261031/out/results.jsonl"
RUN1_OK = (RUN1_DIR / "results_formal.jsonl").exists() and (RUN1_DIR / "results_base.jsonl").exists()
needs_run1 = pytest.mark.skipif(not RUN1_OK, reason="run-1 data not present")


# =============================================================================================== fake R2 output generator (TEST USE ONLY)
FAKE_DATES = ("2020-05-21", "2020-06-04", "2020-07-08")
DATE_SHIFT = {FAKE_DATES[0]: -0.15, FAKE_DATES[1]: 0.0, FAKE_DATES[2]: 0.15}          # run-mean NIS shift by donor date (so that sigma_ref is not zero)
BASE_NIS = {"cal": 1.27, "cons": 0.35, "rstar": 1.99, "rfix": 2.0, "cal_ng": 1.3, "rstar_ng": 2.0}
BASE_SD = {"cal": 0.10, "cons": 0.04, "rstar": 0.02, "rfix": 0.15, "cal_ng": 0.1, "rstar_ng": 0.02}
SET_RV = {"cal": 1.0, "cons": 4.0, "rstar": 0.55, "rfix": 0.55, "cal_ng": 1.0, "rstar_ng": 0.55}
SET_FACTOR = {"cal": 1.0, "cons": 0.3, "rstar": 0.0, "rfix": 1.2, "cal_ng": 1.0, "rstar_ng": 0.0}
FAKE_CFG = dict(fault=(3003, 3004, 3005), cal=tuple(range(3009, 3021)), val=tuple(range(3025, 3037)), drives=R.DRIVES[:5])
FAKE_RVEL = (0.107 ** 2, 0.110 ** 2)          # velocity R of the fake world (rounded; the J weights of a real analysis come from the R table, not from here)
FAKE_TRRP = 1.64376566 + 1.73642802            # tr(R_p)_EN at rv = 1 as in the real R table (the loader refuses a record that differs); the fake S elements use the rounded 1.643 / 1.737, so a hard-coded 3.381 could never reproduce the stored rho
T0_OF = lambda di: 1.6e9 + 1000.0 * di


def default_effects():
    """Fault effects of the fake world: de2 (extra squared one-step prediction error, m^2), noise_var (multiplier of the measurement-noise variance), vel (multiplier of the speed-innovation variance),
    dcov {T: coverage change}, slope (growth exponent of the fork error), late (speed effect only after t0 + 860)."""
    E = {}
    for lb in R.LEVEL_ORDER:
        E[lb] = dict(de2=0.0, noise_var=1.0, vel=1.0, dcov={}, slope=1.0, shift=(0.0, 0.0), late=False)
    # H2 levels: harm at 30 s, tiny position-NIS change (de2 ~ 0.06 m^2 -> dNIS ~ 0.03), strong speed signature
    E["biasdrift:6"].update(de2=0.03, vel=1.1, dcov={10: -0.05, 30: -0.20}, slope=2.0)
    E["biasdrift:16"].update(de2=0.04, vel=3.0, dcov={10: -0.15, 30: -0.40}, slope=2.0)
    E["gap:2"].update(de2=0.03, vel=1.4, dcov={10: -0.10, 30: -0.20}, slope=1.5)
    E["gap:4"].update(de2=0.04, vel=4.0, dcov={10: -0.15, 30: -0.45}, slope=1.5)
    E["delay:0.5"].update(de2=0.004, vel=1.2, dcov={10: -0.10, 30: -0.25}, slope=1.0)
    E["delay:0.3"].update(de2=0.002, vel=1.02, dcov={30: -0.02})
    E["qscale:0.3"].update(de2=0.035, vel=2.0, dcov={10: -0.05, 30: -0.25}, slope=1.0)
    E["qscale:0.1"].update(de2=0.03, vel=6.0, dcov={10: -0.10, 30: -0.45}, slope=1.0)
    E["biasdrift:3"].update(de2=0.015, dcov={30: -0.05})
    # R scale (noise variance), lever, offset
    for lb, f in (("rscale:0.5", 0.25), ("rscale:1.5", 2.25), ("rscale:2.5", 6.25), ("rscale:4", 16.0)):
        E[lb].update(noise_var=f, dcov={10: -0.25, 30: -0.35} if lb == "rscale:4" else ({30: 0.03} if lb == "rscale:0.5" else {}))
    E["lever:8"].update(de2=1.4, shift=(6.4, 4.8), dcov={10: -0.3, 30: -0.03})
    E["lever:16"].update(de2=3.1, shift=(12.8, 9.6), dcov={10: -0.45, 30: -0.05})
    E["offset:16"].update(shift=(11.3, 11.3), dcov={10: -0.45, 30: -0.04})
    E["lever:4"].update(de2=0.4, shift=(3.2, 2.4)); E["lever:2"].update(de2=0.1, shift=(1.6, 1.2))
    for lb in ("biasdrift_late:6", "biasdrift_late:16"):
        E[lb].update(de2=0.01, vel=3.0 if lb.endswith("16") else 1.5, late=True, dcov={30: -0.05})
    E["delay:0.001"].update(de2=0.0)
    return E


def gen_series(wseed, drive_i, rv, eff, date_shift, label):
    """One run's series arrays (dict as stored in the npz) + header + summary means.  The random numbers come from the WORLD seed, so every cell of a world shares the noise realisation
    (as in the real simulation: fault and baseline differ by the fault only); effects are deterministic scalings."""
    rw = np.random.default_rng(wseed); t0 = T0_OF(drive_i); n = 423
    t = t0 + 130.0 + 3.0 * np.arange(n)
    u = rw.random(n); status = np.ones(n, np.int8); status[u < 0.02] = 0; status[(u >= 0.02) & (u < 0.03)] = 2
    rho_k = 0.09 + 0.004 * rw.standard_normal(n)
    z = rw.standard_normal((12, n))
    SEE = rv * 1.643 * (1 + rho_k); SNN = rv * 1.737 * (1 + rho_k); SEN = 0.02 * np.sqrt(SEE * SNN) * np.ones(n); SUU = rv * 64.0 * 1.1 * np.ones(n)
    nv = 0.6 * (1 + date_shift) * eff["noise_var"]
    nE, nN = z[0] * np.sqrt(nv * 1.643 * rv), z[1] * np.sqrt(nv * 1.737 * rv)
    e_base = 0.1 * 1.69 * rv; sde = np.sqrt(e_base / 2 + eff["de2"] / 2)
    eE, eN = z[2] * sde, z[3] * sde
    shE, shN = eff["shift"]
    nuE, nuN = nE - eE, nN - eN
    nis = (nuE ** 2 * SNN - 2 * nuE * nuN * SEN + nuN ** 2 * SEE) / (SEE * SNN - SEN ** 2)
    Sv = rv * np.array(FAKE_RVEL) * 1.1
    vel_var = np.where(t >= t0 + 860.0, eff["vel"], 1.0) if eff["late"] else np.full(n, eff["vel"])
    nuvE = z[4] * np.sqrt(Sv[0] * 0.9 * vel_var); nuvN = z[5] * np.sqrt(Sv[1] * 0.9 * vel_var)
    nisv = nuvE ** 2 / Sv[0] + nuvN ** 2 / Sv[1]
    rposE = rv * 1.643 / SEE * nuE; rposN = rv * 1.737 / SNN * nuN; rposU = 0.3 * z[6]
    rposE, rposN, rposU = (np.where(status == 0, np.nan, v) for v in (rposE, rposN, rposU))
    cols = dict(nis_pos=nis, nis_vel=nisv, nu_E=nuE, nu_N=nuN, nu_U=z[7], S_EE=SEE, S_NN=SNN, S_EN=SEN, S_UU=SUU, nuv_E=nuvE, nuv_N=nuvN,
                Sv_EE=np.full(n, Sv[0]), Sv_NN=np.full(n, Sv[1]), Sv_EN=np.zeros(n), rpos_E=rposE, rpos_N=rposN, rpos_U=rposU, rvel_E=0.03 * z[8], rvel_N=0.03 * z[9],
                ep_E=eE + shE, ep_N=eN + shN, shift_E=np.full(n, shE), shift_N=np.full(n, shN), vf_E=np.full(n, 8.0), vf_N=np.full(n, 3.0),
                ba_x=0.01 * z[10], ba_y=0.01 * z[11], ba_z=0.01 * z[0], bg_x=1e-4 * z[1], bg_y=1e-4 * z[2], bg_z=1e-4 * z[3], chib=6.0 + z[4])
    x = np.stack([cols[c].astype(np.float32) for c in R.SERIES_COLS], 1)
    hdr = dict(t_stat0=t0 + 250.0, t_eff0=t0 + (860.0 if label.startswith("biasdrift_late") else 360.0), t0=t0)
    acc = (status == 1)
    def means(t_from):
        m = acc & (t >= t_from)
        return dict(n_upd=int(m.sum()), nis_mean=float(nis[m].mean()), nis_med=float(np.median(nis[m])), along_mean=float(0.1 * z[8][m].mean()), corr_nis_speed=float(0.2 * z[9][m].mean()))
    sw = {"init": means(hdr["t_stat0"]), "bias": means(hdr["t_eff0"])}          # c2.run_filter: the 'bias' window of EVERY cell starts at t_eff0
    trR = rv * FAKE_TRRP; r_k = (SEE + SNN - trR) / trR                                           # rho as the simulation side stores it: accepted updates, float64, per window
    hdr["trRp_EN"] = trR
    hdr["rho"] = {"init": float(np.median(r_k[acc & (t >= hdr["t_stat0"])])), "bias": float(np.median(r_k[acc & (t >= hdr["t_eff0"])]))}
    return dict(t=t, ci=np.arange(n, dtype=np.int32), s=status, x=x), hdr, sw


def gen_forks(rng, eff, tt0, d_err_scale=1.0):
    from coast.c2 import FORK_COLS
    cols = list(FORK_COLS) + list(R.FORK_EXTRA_COLS)
    nf = 8; a = np.full((nf, len(cols)), np.nan); ix = {c: i for i, c in enumerate(cols)}
    tf = 400.0 + 60.0 * np.arange(nf)
    a[:, ix["t"]] = tf; a[:, ix["t_abs"]] = tf + tt0; a[:, ix["spd"]] = 8.0; a[:, ix["in_eff"]] = 1.0
    for T in R.KEEP_T:
        e2 = (0.4 * T * np.abs(rng.standard_normal(nf))) ** 2 + eff["de2"] * 3 * T ** eff["slope"]
        a[:, ix[f"err{T}"]] = np.sqrt(e2); a[:, ix[f"trP{T}"]] = 0.3 * T ** 2 + 1.0; a[:, ix[f"cov{T}"]] = (rng.random(nf) < 0.9).astype(float)
    return cols, a


def make_fake_output(root, cfg=None, effects=None, seed=0, base_shift_val=0.0, salt=1, failed=(), manifest_sha="fake-manifest"):
    """Write a small fake R2 output in the format of research/phase3/stage6/R2_OUTPUT_SCHEMA.md (worlds/*.jsonl, *.forks.npz, *.series.npz, *.done) under `root`.  Series are written for
    setting 'cal' only (other settings carry the summary statistics).  base_shift_val: added to the donor-date shift of the false-alarm check group (breaks V4 on purpose); salt: changes every
    noise realisation; failed: iterable of (drive, seed, label) whose prepare 'failed' (one jsonl line with setting 'all')."""
    import hashlib
    cfg = FAKE_CFG if cfg is None else cfg; E = default_effects() if effects is None else effects
    root = Path(root); (root / "worlds").mkdir(parents=True, exist_ok=True)
    plan_f, plan_b = sorted(R.expected_cells("fault")), sorted(R.expected_cells("base"))
    rng = np.random.default_rng(seed); failed = set(failed)
    n_files = 0
    for di, drive in enumerate(cfg["drives"]):
        for s in tuple(cfg["fault"]) + tuple(cfg["cal"]) + tuple(cfg["val"]):
            plan = plan_f if s in cfg["fault"] else plan_b
            mode = "formal" if s in cfg["fault"] else "baseline"
            donor = FAKE_DATES[(zlib.crc32(drive.encode()) + s) % 3]; dsh = DATE_SHIFT[donor]
            recs, ser, frk = [], {}, {}
            wshift = 0.0 if s not in cfg["val"] else base_shift_val
            done_labels = set()
            for (label, setting) in plan:
                if (drive, s, label) in failed:
                    if label not in done_labels:
                        recs.append(dict(drive=drive, seed=s, cls=label.split(":")[0], val=None, label=label, setting="all", init={"accepted": False}, failed=True, world=f"{drive}_s{s}", phone="Pixel4", mode=mode))
                        done_labels.add(label)
                    continue
                eff = E.get(label, E["delay:0.001"]) if label != "base" else dict(de2=0.0, noise_var=1.0, vel=1.0, dcov={}, slope=1.0, shift=(0.0, 0.0), late=False)
                rv = SET_RV[setting] if setting != "rstar" else 0.55 * math.exp(0.02 * eff["de2"] + 0.03 * rng.standard_normal())
                key = f"{label}@{setting}"
                rec = dict(drive=drive, seed=s, noise="boot", t_off=0.0, cls=label.split(":")[0] if label != "base" else "none", val=None, label=label, setting=setting, rv=rv, donor=donor, gate=True,
                           init={"accepted": True, "t_start": 100.0}, nfork=8, world=f"{drive}_s{s}", mode=mode, phone="Pixel4", series_key=key, series_file=f"{drive}_s{s}.series.npz")
                if label != "delay:0.001":
                    rec["fork_key"] = key; rec["fork_file"] = f"{drive}_s{s}.forks.npz"
                if setting == "cal":
                    sr, hdr, sw = gen_series(salt * 1_000_003 + 1000 * s + di, di, rv, eff, dsh + wshift, label)
                    ser.update({f"{key}:{k}": v for k, v in sr.items()})
                    rec.update(t_stat0=hdr["t_stat0"], t_eff0=hdr["t_eff0"], t_tr0=hdr["t0"], n_epoch=len(sr["t"]), n_epoch_acc=int((sr["s"] > 0).sum()), rho=hdr["rho"], trRp_EN=hdr["trRp_EN"])
                    rec["stats_win"] = sw; rec["stats"] = dict(sw["init"], n_rej=2)
                else:
                    nis = BASE_NIS[setting] * (1 + dsh) + BASE_SD[setting] * rng.standard_normal() + SET_FACTOR[setting] * (eff["de2"] / 1.84 + BASE_NIS["cal"] * (eff["noise_var"] - 1))
                    sw = {"init": dict(n_upd=900, nis_mean=float(nis)), "bias": dict(n_upd=800, nis_mean=float(nis))}
                    rec["stats_win"] = sw; rec["stats"] = dict(sw["init"], n_rej=2)
                base_cov = 0.92 + 0.01 * rng.standard_normal()
                rec["cov"] = {str(T): float(np.clip(base_cov + eff["dcov"].get(T, 0.0) * (1 if label != "base" else 0) + 0.005 * rng.standard_normal(), 0, 1)) for T in R.KEEP_T}
                rec["cov_eff"] = dict(rec["cov"])
                if setting == "cal" and label != "delay:0.001":
                    frk[key] = gen_forks(rng, eff, 1.6e9 + di, 1.0)
                recs.append(rec)
            stem = f"{drive}_s{s}"; W = root / "worlds"
            with open(W / f"{stem}.jsonl", "w") as f:
                for r in recs:
                    f.write(json.dumps(r) + "\n")
            np.savez(W / f"{stem}.series.npz", cols=np.array(list(R.SERIES_COLS)), **ser)
            fk_cols = np.array(list(next(iter(frk.values()))[0])) if frk else np.array([])
            np.savez(W / f"{stem}.forks.npz", cols=fk_cols, **{k: v[1] for k, v in frk.items()})
            files = {fn: dict(bytes=(W / fn).stat().st_size, sha256=hashlib.sha256((W / fn).read_bytes()).hexdigest(), digest="") for fn in (f"{stem}.jsonl", f"{stem}.forks.npz", f"{stem}.series.npz")}
            (W / f"{stem}.done").write_text(json.dumps(dict(drive=drive, seed=s, world=stem, mode=mode, n_cells=len(recs), python="3.12.3", numpy=np.__version__, scipy="x", manifest_sha=manifest_sha, tend=1500.0, pool_digest="pool-d", rtable_sha256="rt-sha", toff_sha256="toff-sha",
                                                  secs=1.0, secs_per_cell={}, secs_prepare={}, files=files)))
            n_files += 1
    for fn in ("lock_0_10", "run_config_formal.json", "run_config_baseline.json"):               # files the simulation side leaves in the output directory; the analysis ignores them
        (root / fn).write_text(json.dumps(dict(pid=1)))
    (root / "errors").mkdir(exist_ok=True)
    return n_files


def refresh_done(root, stem):
    """Recompute sizes / sha256 in a world's .done after a test altered one of its files on purpose."""
    import hashlib
    W = Path(root) / "worlds"; d = json.loads((W / f"{stem}.done").read_text())
    for fn in d["files"]:
        d["files"][fn].update(bytes=(W / fn).stat().st_size, sha256=hashlib.sha256((W / fn).read_bytes()).hexdigest())
    (W / f"{stem}.done").write_text(json.dumps(d))


# =============================================================================================== helpers for layer 1
def mkrun(drive, seed, label="base", setting="cal", nis=1.0, nisv=None, accepted=True, failed=False, donor="2020-05-21", rv=1.0, cov=None, mech=None):
    r = dict(drive=drive, seed=seed, label=label, setting=setting, donor=donor, rv=rv, failed=failed, accepted=accepted, cov=cov or {}, x={"init": {"nis": nis}, "bias": {"nis": nis}}, mech=mech or {})
    if nisv is not None:
        r["x"]["init"]["nisv"] = nisv; r["x"]["bias"]["nisv"] = nisv
    return r


# =============================================================================================== LAYER 1: unit tests with known answers
def test_constants_follow_the_design():
    assert (R.EQUIV_BOUND, R.SEEN, R.V4_BAND, R.HARM) == (0.2, 0.4, (0.02, 0.10), -0.10)
    assert R.KAPPA_GRID == (0.01, 0.02, 0.05, 0.1, 0.25) and R.WIN_GRID == (30, 60, 300) and (R.KAPPA_MAIN, R.WIN_MAIN) == (0.02, 60)
    assert R.BOOT_B == 10_000 and R.BOOT_SEED == 20261127
    assert len(R.FAULT_SEEDS) == 6 and len(R.CAL_SEEDS) == 16 and len(R.VAL_SEEDS) == 16 and R.RUN1_RECIPE_SEEDS == tuple(range(3003, 3015))
    assert R.LEVEL_NO["delay:0.5"] == 3 and R.LEVEL_NO["gap:4"] == 35 and R.LEVEL_NO["yaw90:1"] == 37 and R.LEVEL_NO["delay:0.001"] == 38 and R.LEVEL_NO["biasdrift_late:16"] == 40
    assert len(R.SET_FIT1) == 15 and len(R.SET_FAIL1) == 10 and len(R.SET_NOEXP1) == 7 and len(R.SET_STRUCT) == 6
    assert len(R.SET_FIT2) == 19 and len(R.SET_FAIL2) == 8 and len(R.SET_NOEXP2) == 5
    assert set(R.SET_FIT1 + R.SET_FAIL1 + R.SET_NOEXP1 + R.SET_STRUCT) == set(R.GRID_LEVELS)          # the four sets of 5.5 partition the 38 levels
    assert len(R.H1_RUN1_REJECTED) == 8 and len(R.H3_RUN1) == 12 and len(R.H5_RUN1) == 11 and len(R.P6_RUN1_STABLE_HI) == 15


def test_expected_cells_counts_and_failed_cells_count_as_present():
    assert len(R.expected_cells("fault")) == 100 and len(R.expected_cells("base")) == 6
    # the 15 new cells = fault plan minus run 1's 85
    new = {("qscale:0.1", "cons"), ("qscale:0.1", "rstar"), ("qscale:0.3", "cons"), ("qscale:0.3", "rstar"), ("delay:0.001", "cal"), ("base", "rfix"), ("biasdrift_late:6", "cal"), ("biasdrift_late:16", "cal")} \
        | {(lb, "rfix") for lb in R.H2_LEVELS}
    assert len(new) == 15 and new <= R.expected_cells("fault")
    cfg = dict(fault=(3003,), cal=(3009,), val=(3025,))
    drives = ("d1",)
    runs = [dict(drive="d1", seed=3003, label=lb, setting=st, failed=(lb == "gap:4")) for lb, st in R.expected_cells("fault")]
    runs += [dict(drive="d1", seed=s, label=lb, setting=st, failed=False) for s in (3009, 3025) for lb, st in R.expected_cells("base")]
    v = R.v0_completeness(runs, cfg, drives)
    assert v["ok"] and v["n_fault_expected"] == 1 and v["n_base_expected"] == 2
    runs2 = [r for r in runs if not (r["seed"] == 3009)]
    assert not R.v0_completeness(runs2, cfg, drives)["ok"] and R.v0_completeness(runs2, cfg, drives)["missing_worlds"] == [("d1", 3009)]
    runs3 = [r for r in runs if not (r["seed"] == 3003 and r["label"] == "gap:4" and r["setting"] == "cal")]
    v3 = R.v0_completeness(runs3, cfg, drives)
    assert not v3["ok"] and v3["n_missing_cells"] == 1


def test_empirical_threshold_quantile_definition():
    x = np.arange(0, 101, dtype=float)                       # numpy linear interpolation: q = 0.025 -> 2.5
    t = R.quantile_thresholds(x, 0.05)
    assert (t["lo"], t["hi"], t["up"], t["dn"]) == (2.5, 97.5, 95.0, 5.0) and t["n"] == 101 and t["med"] == 50.0
    y = np.array([1.0, 2.0, 3.0, 4.0, np.nan])                # NaN dropped
    assert R.quantile_thresholds(y, 0.5)["n"] == 4 and R.quantile_thresholds(y, 0.5)["lo"] == pytest.approx(np.quantile([1, 2, 3, 4], 0.25))
    assert R.rejects(np.array([-1.0, 0.0, 99.0, 100.0, np.nan]), dict(lo=0.0, hi=99.0), "two").tolist() == [True, False, False, True, False]
    assert R.rejects(5.0, dict(up=5.0), "up") == False and R.rejects(5.0001, dict(up=5.0), "up") == True    # strictly beyond
    # same as the frozen run-1 convention
    rng = np.random.default_rng(1); v = rng.normal(size=57)
    ref = an._thr_from(v, 0.05)
    mine = R.quantile_thresholds(v, 0.05)
    assert all(mine[k] == pytest.approx(ref[k], abs=0) for k in ("up", "dn", "lo", "hi", "med", "sd"))


def test_weighted_quantiles_equal_the_replicated_sample():
    rng = np.random.default_rng(3); x = rng.normal(size=23); W = rng.integers(0, 4, (9, 23)); W[2] = 0; W[3, :] = 0; W[3, 5] = 1
    qs = [0.025, 0.5, 0.95]
    Q = R.weighted_quantiles(x, W, qs, block=4)
    for b in range(9):
        rep = np.repeat(x, W[b])
        if len(rep) == 0:
            assert np.isnan(Q[b]).all()
        else:
            assert Q[b] == pytest.approx(np.quantile(rep, qs), abs=1e-12)


def test_count_matrix():
    M = R.count_matrix(np.array([[0, 0, 2], [1, 1, 1]]), 3)
    assert M.tolist() == [[2, 0, 1], [0, 3, 0]]


def test_cusum_recursion_reset_and_run_maximum():
    y = [1, 2, 0, 0, 3]
    g = R.cusum_series(y, mu0=1.0, kappa=0.5, direction="up")
    assert g.tolist() == [0.0, 0.5, 0.0, 0.0, 1.5]                         # g_k = max(0, g_{k-1} + y - mu0 - kappa), reset to 0
    assert R.cusum_max(y, 1.0, 0.5, "up") == 1.5 == g.max()
    gd = R.cusum_series(y, 1.0, 0.5, "dn")
    assert gd.tolist() == [0.0, 0.0, 0.5, 1.0, 0.0] and R.cusum_max(y, 1.0, 0.5, "dn") == 1.0
    rng = np.random.default_rng(0)
    for _ in range(20):                                                       # closed form == recursion
        yy = rng.normal(1.3, 1.5, rng.integers(5, 300)); mu, kap = rng.normal(1.2, .2), abs(rng.normal(.05, .03))
        for dr in ("up", "dn"):
            assert R.cusum_max(yy, mu, kap, dr) == pytest.approx(R.cusum_series(yy, mu, kap, dr).max(), abs=1e-9)
    assert np.isnan(R.cusum_max([], 0, 0))
    # a constant shift above mu0 + kappa makes the statistic grow linearly: M = n (shift - kappa)
    assert R.cusum_max(np.full(100, 1.5), 1.0, 0.1) == pytest.approx(100 * 0.4)


def test_window_extreme_and_short_runs():
    y = [1, 2, 3, 4, 5]
    assert R.window_means(y, 2).tolist() == [1.5, 2.5, 3.5, 4.5]
    assert R.window_extreme(y, 2, "max") == 4.5 and R.window_extreme(y, 2, "min") == 1.5 and R.window_extreme(y, 5, "max") == 3.0
    assert np.isnan(R.window_extreme(y, 6, "max"))                          # fewer updates than N -> excluded (NaN)
    assert R.window_extreme(y, 1, "max") == 5.0


def test_c0_tanil_threshold():
    thr1 = float(R._st.chi2.ppf(0.95, 2))                                   # 5.991
    assert R.c0_exceed([thr1 - 0.01]) == (0.0, 0.0) and R.c0_exceed([thr1 + 0.01]) == (1.0, 1.0)
    # exceeds at k = 1 but not at the end
    assert R.c0_exceed([7.0, 0.0, 0.0]) == (0.0, 1.0)
    assert all(np.isnan(v) for v in R.c0_exceed([]))


def test_effect_size_and_three_denominators():
    nD = 2
    num = R.Vec(np.array([0, 0, 1]), np.zeros(3, int), np.zeros(3, int), np.array([0.1, 0.3, 0.0]))
    cal = R.Vec(np.array([0, 0, 1, 1]), np.zeros(4, int), np.array([0, 0, 1, 1]), np.array([1.0, 2.0, 3.0, 4.0]))
    N, s1, d1 = R.effect_point(num, cal, nD, "D1")
    assert N == pytest.approx(0.1) and s1 == pytest.approx(np.std([1, 2, 3, 4], ddof=1)) and d1 == pytest.approx(0.1 / 1.2909944487358056)
    N, s2, d2 = R.effect_point(num, cal, nD, "D2")                          # D2: (1-1.5)^2 *2 + (3-3.5)^2 *2 = 1 ; df = 4 - 2
    assert s2 == pytest.approx(np.sqrt(0.5)) and d2 == pytest.approx(0.1 / np.sqrt(0.5))
    assert R.within_donor_sd([1, 2, 3, 4], [0, 0, 1, 1]) == pytest.approx(np.sqrt(0.5))
    d3 = R.d3_stats(num)                                                    # D3: same-sign share and dz
    assert d3["p_plus"] == pytest.approx(2 / 3) and d3["p_minus"] == 0 and d3["p_same"] == pytest.approx(2 / 3)
    assert d3["dz"] == pytest.approx(np.mean([0.1, 0.3, 0.0]) / np.std([0.1, 0.3, 0.0], ddof=1))
    # the numerator is a mean of drive means (each drive weight 1), not a mean of worlds
    assert R.mean_of_drive_means(num, nD) == pytest.approx(0.1) and num.x.mean() == pytest.approx(0.4 / 3)


def _direct_boot_effect(num, cal, idx_row, nD, denom="D1", nG=1):
    """Plain re-implementation of one resample (no sufficient statistics)."""
    mus = []; xs = []; gs = []
    for i in idx_row:
        v = num.x[num.d == i]
        if len(v):
            mus.append(v.mean())
        xs.append(cal.x[cal.d == i]); gs.append(cal.g[cal.d == i])
    xs = np.concatenate(xs); gs = np.concatenate(gs)
    den = np.std(xs, ddof=1) if denom == "D1" else R.within_donor_sd(xs, gs)
    return np.mean(mus) / den if mus else np.nan


def test_cluster_bootstrap_matches_direct_resampling_and_is_reproducible():
    rng = np.random.default_rng(5); nD = 7
    nd = rng.integers(1, 5, nD); num = R.Vec(np.repeat(np.arange(nD), nd), np.zeros(nd.sum(), int), np.zeros(nd.sum(), int), rng.normal(0.2, 0.1, nd.sum()))
    nc = rng.integers(2, 6, nD); cal = R.Vec(np.repeat(np.arange(nD), nc), np.zeros(nc.sum(), int), rng.integers(0, 3, nc.sum()), rng.normal(1.3, 0.3, nc.sum()))
    idx = R.boot_idx(hyp=2, level=28, nclusters=nD, B=40)
    assert (idx == R.boot_idx(2, 28, nD, 40)).all() and not (idx == R.boot_idx(2, 29, nD, 40)).all() and not (idx == R.boot_idx(3, 28, nD, 40)).all()
    assert (idx == np.random.default_rng([R.BOOT_SEED, 2, 28]).integers(0, nD, (40, nD))).all()                       # the seed rule of design 3.4
    M = R.count_matrix(idx, nD)
    for denom in ("D1", "D2"):
        rep = R.boot_effect(num, cal, M, 3, denom)
        direct = np.array([_direct_boot_effect(num, cal, row, nD, denom) for row in idx])
        assert rep == pytest.approx(direct, rel=1e-9, abs=1e-12)
    # replicate of the numerator alone
    assert R.boot_num(num, M) == pytest.approx([np.mean([num.x[num.d == i].mean() for i in row if (num.d == i).any()]) for row in idx], abs=1e-12)
    # percentile interval = numpy linear quantiles of the finite replicates; NaN replicates are counted, not hidden
    lo, hi, bad = R.interval(np.array([1.0, 2.0, 3.0, 4.0, np.nan]))
    assert (lo, hi, bad) == (pytest.approx(1.075), pytest.approx(3.925), 1)


def test_donor_date_cluster_bootstrap_weights():
    nD, nG = 2, 3
    # worlds: drive 0 has dates 0,1 ; drive 1 has dates 1,2
    num = R.Vec(np.array([0, 0, 1, 1]), np.zeros(4, int), np.array([0, 1, 1, 2]), np.array([1.0, 3.0, 5.0, 7.0]))
    cal = R.Vec(np.array([0, 0, 1, 1]), np.zeros(4, int), np.array([0, 1, 1, 2]), np.array([1.0, 2.0, 3.0, 4.0]))
    Mg = np.array([[1, 1, 1], [2, 0, 0], [0, 2, 0], [0, 0, 3], [0, 0, 0]])          # draws of the three dates
    rep = R.boot_num_donor(num, Mg, nD)
    # row 0: drive0 = mean(1,3)=2, drive1 = mean(5,7)=6 -> 4.0
    # row 1: only date 0 drawn twice: drive 0 weight on world (date 0) -> 1.0 ; drive 1 has no weight -> left out -> 1.0
    # row 2: date 1 twice: drive 0 -> 3.0 ; drive 1 -> 5.0 -> 4.0
    # row 3: date 2 three times: drive 0 left out ; drive 1 -> 7.0
    assert rep[:4] == pytest.approx([4.0, 1.0, 4.0, 7.0]) and np.isnan(rep[4])
    sd = R.boot_sd_d1_donor(cal, Mg)
    assert sd[0] == pytest.approx(np.std([1, 2, 3, 4], ddof=1))
    assert np.isnan(sd[1]) and np.isnan(sd[3])                                       # a replicated single value has zero spread -> denominator undefined (counted, not hidden)
    assert sd[2] == pytest.approx(np.std([2, 2, 3, 3], ddof=1))                      # frequency weights == the replicated sample
    eff = R.boot_effect_donor(num, cal, Mg, nD)
    assert eff[0] == pytest.approx(4.0 / np.std([1, 2, 3, 4], ddof=1)) and np.isnan(eff[1]) and eff[2] == pytest.approx(4.0 / np.std([2, 2, 3, 3], ddof=1))


def test_equivalence_decision_and_v4_gate_boundaries():
    assert R.in_closed_interval(-0.2, 0.2) and R.in_closed_interval(-0.05, 0.19) and not R.in_closed_interval(-0.2001, 0.0) and not R.in_closed_interval(0.0, 0.2001)
    assert not R.in_closed_interval(np.nan, 0.1) and R.in_closed_interval(-0.1, 0.1, 0.1)
    for k in (2, 10):
        assert R.v4_pass(k / 100)                                           # end points 0.02 and 0.10 pass
    assert not R.v4_pass(1 / 100) and not R.v4_pass(11 / 100) and not R.v4_pass(np.nan)
    assert R.invisible(0.3999) and not R.invisible(0.4) and R.seen_side(0.4) and not R.seen_side(0.3999) and not R.invisible(np.nan)


def test_holm_and_one_sided_t_against_hand_values():
    adj, rej = R.holm([0.01, 0.04, 0.03])
    assert adj.tolist() == pytest.approx([0.03, 0.06, 0.06]) and rej.tolist() == [True, False, False]
    adj2, _ = R.holm([0.5, 0.001])                                          # monotone, capped at 1
    assert adj2.tolist() == pytest.approx([0.5, 0.002])
    d = np.array([-0.20, -0.25, -0.30, -0.15])                              # H0 mean >= -0.10
    mean, se, t, p = R.one_sided_t(d)
    assert mean == pytest.approx(-0.225) and se == pytest.approx(np.std(d, ddof=1) / 2) and t == pytest.approx((mean + 0.10) / se)
    assert p == pytest.approx(R._st.t.cdf(t, 3))
    assert np.isnan(R.one_sided_t(np.array([-0.2, -0.3]))[3])                               # fewer than 3 drives: no test


def test_power_point_is_a_mean_of_drive_means_and_bootstrap_matches_direct():
    nD = 3
    fault = R.Vec(np.array([0, 0, 0, 1, 2, 2]), np.zeros(6, int), np.zeros(6, int), np.array([5.0, 5.0, 0.0, 5.0, 0.0, 0.0]))
    thr = dict(lo=-1.0, hi=1.0)
    rej = R.Vec(fault.d, fault.s, fault.g, R.rejects(fault.x, thr, "two").astype(float))
    assert R.power_point(rej, nD) == pytest.approx(np.mean([2 / 3, 1.0, 0.0]))            # not the pooled 3/6
    # bootstrap with recalibration == explicit loop
    rng = np.random.default_rng(11); cal_x = rng.normal(0, 1, 90); cal_d = np.repeat(np.arange(nD), 30)
    fault2 = R.Vec(fault.d, fault.s, fault.g, np.array([3.0, 0.1, 2.5, -3.0, 0.2, -0.3]))
    idx = R.boot_idx(3, 1, nD, 60); M = R.count_matrix(idx, nD)
    for mode, alpha in (("two", 0.05), ("up", 0.05), ("dn", 0.05), ("two", 0.10)):
        rep = R.boot_power(cal_x, cal_d, fault2, M, mode, alpha)
        for b in range(0, 60, 7):
            xs = np.concatenate([cal_x[cal_d == i] for i in idx[b]]); thr_b = R.quantile_thresholds(xs, alpha)
            r_ = R.rejects(fault2.x, thr_b, mode).astype(float)
            per = [r_[fault2.d == i].mean() for i in idx[b] if (fault2.d == i).any()]
            assert rep[b] == pytest.approx(np.mean(per), abs=1e-12)


def test_unpaired_and_paired_eval_known_answers_and_upper_bound():
    nD = 2
    cal = R.Vec(np.repeat([0, 1], 50), np.zeros(100, int), np.zeros(100, int), np.tile(np.linspace(0, 1, 50), 2))   # both drives identical: thresholds do not move with the resample
    val = R.Vec(np.zeros(100, int), np.zeros(100, int), np.zeros(100, int), np.linspace(0, 1, 100))
    fault_hi = R.Vec(np.array([0, 1]), np.zeros(2, int), np.zeros(2, int), np.array([5.0, 5.0]))
    e = R.unpaired_eval(cal, val, fault_hi, nD, "two", 0.05, hyp=3, level_no=1, B=200)
    thr = np.quantile(np.tile(np.linspace(0, 1, 50), 2), [0.025, 0.975])
    assert e["thr"]["lo"] == pytest.approx(thr[0]) and e["thr"]["hi"] == pytest.approx(thr[1])
    assert e["fa"] == pytest.approx(((val.x < thr[0]) | (val.x > thr[1])).mean()) and e["power"] == 1.0 and e["ci"] == (1.0, 1.0) and e["ub95"] == 1.0
    fault_in = R.Vec(np.array([0, 1]), np.zeros(2, int), np.zeros(2, int), np.array([0.5, 0.5]))
    e0 = R.unpaired_eval(cal, val, fault_in, nD, "two", 0.05, hyp=3, level_no=1, B=200)
    assert e0["power"] == 0.0 and e0["ub95"] == 0.0 and e0["v4"] == R.v4_pass(e0["fa"])
    # paired: seed pairs of a drive -> ordered pairs a != b
    v1 = R.Vec(np.array([0, 0, 0, 1, 1]), np.array([1, 2, 3, 1, 2]), np.zeros(5, int), np.array([1.0, 2.0, 4.0, 10.0, 10.5]))
    pr = R.seed_pair_diff_vec(v1)
    assert len(pr) == 3 * 2 + 2 * 1 and sorted(pr.x[pr.d == 0].tolist()) == sorted([1 - 2, 1 - 4, 2 - 1, 2 - 4, 4 - 1, 4 - 2]) and sorted(pr.x[pr.d == 1].tolist()) == [-0.5, 0.5]
    cells = [dict(drive=f"d{d}", seed=s, label="base", setting="cal", failed=False, stats_win={w: {"nis_mean": x, "along_mean": 0.0, "corr_nis_speed": 0.0} for w in ("init", "bias")}, cls="none", rv=1.0)
             for d, s, x in zip(v1.d, v1.s, v1.x)]
    ref = an.seed_pair_diffs(cells, "cal", "nis", "init")                    # frozen run-1 implementation (order: by drive name, then ordered pairs)
    assert sorted(ref.tolist()) == sorted(pr.x.tolist())
    with pytest.raises(ValueError):
        R.seed_pair_diff_vec(R.Vec(np.array([0, 0]), np.array([1, 1]), np.zeros(2, int), np.array([1.0, 2.0])))


def test_pred_formulas_zero_prediction_and_agreement_criterion():
    rho0 = 0.09; D = R.mech_D(rho0, 3.381)
    assert D == pytest.approx(1.09 * 3.381 / 2)
    # world table by hand: two drives, one seed each; base NIS 1.2, rho .09 ; fault NIS 1.5, rho .12, extra squared error +0.5
    runs = []
    for d, de in (("A", 0.5), ("B", 1.0)):
        runs.append(mkrun(d, 3003, "base", nis=1.2, mech=dict(init=dict(e2=1.0, nn2=2.0, ne=0.1, nu2=3.0), rho=0.09), cov={30: .9}))
        runs.append(mkrun(d, 3003, "biasdrift:6", nis=1.2 + de / D, mech=dict(init=dict(e2=1.0 + de, nn2=2.0, ne=0.1, nu2=3.0 + de), bias=dict(e2=1.0 + de, nn2=2.0, ne=0.1, nu2=3.0 + de), rho=0.12), cov={30: .8}))
        runs.append(mkrun(d, 3003, "rscale:2.5", nis=1.2 * 6.25 / 1.09, mech=dict(init=dict(e2=1.0, nn2=2.0 * 6.25, ne=0.1, nu2=1.0), rho=0.09)))
    for r in runs:
        r["mech"].setdefault("bias", r["mech"]["init"]) if r["mech"] else None
    idx = R.RunIndex(runs, dict(fault=(3003,), cal=(), val=()))
    T = R.mech_world_table(idx, "biasdrift:6", rho0, 3.381)
    assert T["pred1"].tolist() == pytest.approx([0.5 / D, 1.0 / D])
    assert T["pred2"].tolist() == pytest.approx([0.5 / D + 1.2 * (1.09 / 1.12 - 1), 1.0 / D + 1.2 * (1.09 / 1.12 - 1)])      # Pred-2 adds the S-scaling term
    assert np.isnan(T["predR"]).all()
    TR = R.mech_world_table(idx, "rscale:2.5", rho0, 3.381)
    assert TR["predR"].tolist() == pytest.approx([1.2 * ((rho0 + 6.25) / (rho0 + 1) - 1)] * 2)                            # Pred-R: NIS_base ((rho0 + s^2)/(rho0 + 1) - 1)
    assert T["t_noise"].tolist() == pytest.approx([0.0, 0.0]) and T["t_cross"].tolist() == pytest.approx([0.0, 0.0])        # unchanged noise terms -> decomposition = pred error
    # tolerance and boundary: tol = max(0.1 sigma_ref, 0.25 |obs|)
    assert R.mech_tol(0.3, 0.05) == pytest.approx(0.03) and R.mech_tol(0.3, -0.4) == pytest.approx(0.1)
    Tz = dict(d=np.array([0, 1]), s=np.array([1, 1]), g=np.array([0, 0]), obs=np.array([0.10, 0.10]), pred1=np.array([0.10 + 0.03, 0.10 + 0.03]))
    a = R.mech_agreement(Tz, "pred1", 0.3, 0.10, 2, 1, 0, B=50)               # |obs| = .1 -> tol = max(.03, .025) = .03 ; diff exactly +.03 -> end point included
    assert a["tol"] == pytest.approx(0.03) and a["agree"] and a["kind"] == "floor"            # |obs| = 0.1 < 0.4 sigma_ref = 0.12: floor type
    Tz["pred1"] = np.array([0.10 + 0.0301, 0.10 + 0.0301])
    assert not R.mech_agreement(Tz, "pred1", 0.3, 0.10, 2, 1, 0, B=50)["agree"]
    z = R.mech_agreement(Tz, "zero", 0.3, 0.10, 2, 1, 0, B=50)               # zero prediction: pred - obs = -obs = -0.1, outside +-0.03
    assert z["diff"] == pytest.approx(-0.10) and not z["agree"]
    big = dict(Tz, obs=np.array([0.2, 0.2]), pred1=np.array([0.2 + 0.05, 0.2 + 0.05]))
    ab = R.mech_agreement(big, "pred1", 0.3, 0.2, 2, 1, 0, B=50)           # |obs| = .2 >= .12 -> 'proportional', tol = max(.03, .05) = .05 (end point)
    assert ab["tol"] == pytest.approx(0.05) and ab["agree"] and ab["kind"] == "proportional"
    small = dict(Tz, obs=np.array([0.01, 0.01]))
    zs = R.mech_agreement(small, "zero", 0.3, 0.01, 2, 1, 0, B=50)           # |obs| < 0.4 sigma_ref -> 'floor' type, zero prediction agrees too
    assert zs["agree"] and zs["kind"] == "floor"


def test_h6_rule():
    fit2 = list(R.SET_FIT2)
    zero = {lb: True for lb in fit2}; p2 = {lb: True for lb in fit2}
    rs = dict(R.PREDR_EXPECT_AGREE)
    v = R.h6_verdict(fit2, zero, p2, rs)
    assert v["n_mstar"] == 0 and v["mstar_verdict"].startswith("NO DISCRIMINATION") and v["mr_verdict"] == "PASS" and v["mr_n"] == 4
    for lb in fit2[:3]:
        zero[lb] = False
    assert R.h6_verdict(fit2, zero, p2, rs)["mstar_verdict"].startswith("NO DISCRIMINATION")            # 3 < 4
    zero[fit2[3]] = False
    assert R.h6_verdict(fit2, zero, p2, rs)["mstar_verdict"].startswith("CONSISTENT")
    p2[fit2[0]] = False                                                                                  # 3 of 4 = 75 % < 80 %
    assert R.h6_verdict(fit2, zero, p2, rs)["mstar_verdict"].startswith("NOT CONSISTENT")
    zero[fit2[4]] = False                                                                                # 5 in M*, 4 of 5 = 80 % -> consistent
    assert R.h6_verdict(fit2, zero, p2, rs)["mstar_verdict"].startswith("CONSISTENT")
    rs2 = dict(rs, **{"rscale:0.5": False, "rscale:1.5": False})
    assert R.h6_verdict(fit2, zero, p2, rs2)["mr_n"] == 2 and R.h6_verdict(fit2, zero, p2, rs2)["mr_verdict"] == "FAIL"
    assert R.h6_verdict(fit2, zero, p2, dict(rs, **{"rscale:0.5": False}))["mr_verdict"] == "PASS"       # 3 of 4 is enough


def _rand_kalman(rng, ns=5):
    A = rng.normal(size=(ns, ns)); P = A @ A.T + 0.5 * np.eye(ns)
    H = np.zeros((3, ns)); H[:, :3] = np.eye(3); V = np.diag([1.6, 1.7, 64.0]) * 0.8
    return P, H, V


def test_joerger_pervan_residual_and_nis_identities():
    rng = np.random.default_rng(2)
    for _ in range(10):
        P, H, V = _rand_kalman(rng); nu = rng.normal(size=3) * [1.5, 1.5, 6.0]
        a = R.kalman_update_algebra(P, H, V, nu)
        assert a["r"] == pytest.approx(a["r_formula"], abs=1e-9)                          # r = (I - HK) nu = V S^-1 nu
        assert a["nis"] == pytest.approx(a["nis_resid"], rel=1e-9)                        # weighting the residual with its own covariance V S^-1 V gives the NIS
        assert a["nis"] == pytest.approx(a["J"] + a["corr"], rel=1e-9)                    # NIS = r'V^-1 r + dx' P^-1 dx
        assert a["J"] < a["nis"]
    # NOT exact for the stored quantities: horizontal-only version of the 3-D update
    P, H, V = _rand_kalman(rng); nu = np.array([1.2, -0.7, 2.5]); a = R.kalman_update_algebra(P, H, V, nu)
    S = a["S"]; nis_en = float(nu[:2] @ np.linalg.inv(S[:2, :2]) @ nu[:2])
    j_en = float(a["r"][0] ** 2 / V[0, 0] + a["r"][1] ** 2 / V[1, 1])
    assert abs(nis_en - a["nis"]) > 1e-6 and abs(j_en - a["J"]) > 1e-6 and abs(j_en - nis_en) > 1e-6        # the 2-D / J^EN versions are only approximations (design N1)
    # sequential updates (position 3-D, then velocity 2-D): five-dimensional chain rule
    ns = 5; A = rng.normal(size=(ns, ns)); P = A @ A.T + 0.5 * np.eye(ns)
    Hp = np.zeros((3, ns)); Hp[:, :3] = np.eye(3); Hv = np.zeros((2, ns)); Hv[:, 3:5] = np.eye(2)
    Vp = np.diag([1.6, 1.7, 64.0]); Vv = np.diag([0.011, 0.012])
    nup = np.array([1.0, -0.5, 3.0]); nuv0 = np.array([0.1, -0.2])
    Sp = Hp @ P @ Hp.T + Vp; Kp = P @ Hp.T @ np.linalg.inv(Sp); Pp = P - Kp @ Sp @ Kp.T
    # the velocity innovation after the position update: nuv = nuv0 - Hv Kp nup
    nuv = nuv0 - Hv @ Kp @ nup; Sv = Hv @ Pp @ Hv.T + Vv
    H5 = np.vstack([Hp, Hv]); V5 = np.zeros((5, 5)); V5[:3, :3] = Vp; V5[3:, 3:] = Vv
    nu5 = np.r_[nup, nuv0]; S5 = H5 @ P @ H5.T + V5
    assert float(nu5 @ np.linalg.inv(S5) @ nu5) == pytest.approx(float(nup @ np.linalg.inv(Sp) @ nup) + float(nuv @ np.linalg.inv(Sv) @ nuv), rel=1e-9)
    a5 = R.kalman_update_algebra(P, H5, V5, nu5)
    assert a5["nis"] == pytest.approx(a5["nis_resid"], rel=1e-9) and a5["nis"] == pytest.approx(a5["J"] + a5["corr"], rel=1e-9)
    # J terms from stored residual columns
    jen, jfull = R.jp_terms(np.array([[1.0, 2.0, 3.0], [np.nan] * 3]), np.array([[0.1, 0.2], [0.1, 0.2]]), rv=2.0, rcal=dict(pos=(1.643, 1.737, 64.0), vel=(0.107 ** 2, 0.110 ** 2)))
    assert jen[0] == pytest.approx(1 / (2 * 1.643) + 4 / (2 * 1.737))
    assert jfull[0] == pytest.approx(1 / (2 * 1.643) + 4 / (2 * 1.737) + 9 / (2 * 64) + 0.01 / (2 * 0.107 ** 2) + 0.04 / (2 * 0.110 ** 2))
    assert jfull[1] == pytest.approx(0.01 / (2 * 0.107 ** 2) + 0.04 / (2 * 0.110 ** 2))      # position update skipped -> velocity term only


def _tiny_series(n=40, seed=0, t_start=100.0):
    rng = np.random.default_rng(seed)
    t = t_start + np.arange(n, dtype=float); st = np.ones(n, np.int8); st[3] = 0; st[7] = 2; st[20] = 2
    SEE = np.full(n, 1.8); SNN = np.full(n, 1.9); SEN = np.full(n, 0.05); nuE = rng.normal(size=n); nuN = rng.normal(size=n)
    nis = (nuE ** 2 * SNN - 2 * nuE * nuN * SEN + nuN ** 2 * SEE) / (SEE * SNN - SEN ** 2)
    eE, eN = rng.normal(size=n), rng.normal(size=n); shE, shN = 2.0, -1.0
    vE, vN = 0.1 * rng.normal(size=n), 0.1 * rng.normal(size=n)
    cols = dict(nis_pos=nis, nis_vel=(vE ** 2 + vN ** 2) / 0.01, nu_E=nuE, nu_N=nuN, nu_U=np.zeros(n), S_EE=SEE, S_NN=SNN, S_EN=SEN, S_UU=np.full(n, 70.0), nuv_E=vE, nuv_N=vN,
                Sv_EE=np.full(n, .01), Sv_NN=np.full(n, .01), Sv_EN=np.zeros(n), rpos_E=nuE * 0.9, rpos_N=nuN * 0.9, rpos_U=np.zeros(n), rvel_E=np.zeros(n), rvel_N=np.zeros(n),
                ep_E=eE + shE, ep_N=eN + shN, shift_E=np.full(n, shE), shift_N=np.full(n, shN), vf_E=np.ones(n), vf_N=np.ones(n),
                ba_x=np.zeros(n), ba_y=np.zeros(n), ba_z=np.zeros(n), bg_x=np.zeros(n), bg_y=np.zeros(n), bg_z=np.zeros(n), chib=np.zeros(n))
    cols["rpos_E"][3] = np.nan; cols["rpos_N"][3] = np.nan; cols["rpos_U"][3] = np.nan
    ser = dict(t=t, ci=np.arange(n), status=st, **{k: v.astype(np.float32) for k, v in cols.items()})
    return ser, cols, t, st, nis


def test_series_features_windows_measurement_frame_error_and_rho():
    ser, cols, t, st, nis = _tiny_series()
    hdr = dict(t_stat0=110.0, t_eff0=125.0, t0=0.0, trRp_EN=3.381)
    f = R.series_features(ser, hdr, rv=1.0)
    m_init = (st == 1) & (t >= 110.0); m_bias = (st == 1) & (t >= 125.0)
    assert f["x"]["init"]["nis"] == pytest.approx(np.float32(nis)[m_init].astype(float).mean(), rel=1e-12) and f["x"]["init"]["n"] == int(m_init.sum())
    assert f["x"]["bias"]["n"] == int(m_bias.sum()) < f["x"]["init"]["n"]                           # status 0 and 2 never enter; windows by t >= t_stat0 / t_eff0
    e2 = (cols["ep_E"] - 2.0) ** 2 + (cols["ep_N"] + 1.0) ** 2                                       # e = ep - shift (measurement frame)
    assert f["mech"]["init"]["e2"] == pytest.approx(e2.astype(np.float32).astype(float)[m_init].mean(), rel=1e-5)
    n_E, n_N = cols["nu_E"] + (cols["ep_E"] - 2.0), cols["nu_N"] + (cols["ep_N"] + 1.0)                # n = nu + e  (nu = n - e)
    assert f["mech"]["init"]["nn2"] == pytest.approx((n_E ** 2 + n_N ** 2)[m_init].mean(), rel=1e-4)
    # identity |nu|^2 = |n|^2 - 2 n.e + |e|^2 on the window means
    assert f["mech"]["init"]["nu2"] == pytest.approx(f["mech"]["init"]["nn2"] - 2 * f["mech"]["init"]["ne"] + f["mech"]["init"]["e2"], rel=1e-4)
    ex = ((st == 1) | (st == 2)) & (t >= 110.0)
    assert f["mech"]["rho"] == pytest.approx(np.median(((1.8 + 1.9) - 3.381) / 3.381 * np.ones(ex.sum())))      # executed updates (status 1 or 2) only
    assert f["seq"]["t"].tolist() == t[m_init].tolist() and f["seq"]["y_pj"] == pytest.approx(f["seq"]["y_pos"] + f["seq"]["y_vel"]) and f["seq"]["t_eff0"] == 125.0
    # V2 self-consistency: passes on clean data, fails when a stored column is altered
    sw = dict(init=dict(nis_mean=float(nis[m_init].mean())), bias=dict(nis_mean=float(nis[m_bias].mean())))
    rho_ok = {w: float(np.median(((np.float64(ser["S_EE"]) + np.float64(ser["S_NN"]) - 3.381) / 3.381)[(st == 1) & (t >= t0_)])) for w, t0_ in (("init", 110.0), ("bias", 125.0))}
    hdr_nr, hdr = hdr, dict(hdr, rho=rho_ok)                                                              # (hdr_nr: header without rho)
    assert R.selfcheck_series(ser, hdr, sw, 1.0)["ok"]
    bad = dict(ser); bad["nis_pos"] = ser["nis_pos"].copy(); bad["nis_pos"][12] *= 1.01
    assert not R.selfcheck_series(bad, hdr, sw, 1.0)["ok"]
    sw_bad = dict(init=dict(nis_mean=float(nis[m_init].mean()) * (1 + 1e-4)), bias=sw["bias"])
    assert not R.selfcheck_series(ser, hdr, sw_bad, 1.0)["ok"]
    assert R.selfcheck_series(ser, hdr, sw, 1.0)["ok"] and R.selfcheck_series(ser, hdr, sw, 1.0)["rel_rho"] < 1e-5
    assert not R.selfcheck_series(ser, dict(hdr, rho=dict(rho_ok, init=rho_ok["init"] + 0.01)), sw, 1.0)["ok"]
    r_miss = R.selfcheck_series(ser, hdr_nr, sw, 1.0); assert not r_miss["ok"] and r_miss["rho_missing"]       # a successful cell without rho is a V2 failure
    # V2 (b): the speed NIS is recomputed from nuv and Sv (the speed detectors come from the series only)
    badv = dict(ser); badv["nis_vel"] = ser["nis_vel"].copy(); badv["nis_vel"][9] *= 1.01
    r_ = R.selfcheck_series(badv, hdr, sw, 1.0); assert not r_["ok"] and r_["max_rel_nisvel_rows"] > 5e-3 and R.selfcheck_series(ser, hdr, sw, 1.0)["max_rel_nisvel_rows"] < 1e-5
    # V2 (a): ONLY the accepted-updates definition is accepted: a rho computed over the executed updates (status 1 or 2) must fail when it differs
    sd_ = dict(ser); sd_["S_EE"] = (1.8 + 0.05 * np.arange(len(t))).astype(np.float32); sd_["S_EE"][20] = 9.0        # ramp + outlier at a status-2 update
    med = lambda m: float(np.median(((np.float64(sd_["S_EE"]) + np.float64(sd_["S_NN"]) - 3.381) / 3.381)[m]))
    acc_ = {w: med((st == 1) & (t >= t0_)) for w, t0_ in (("init", 110.0), ("bias", 125.0))}
    exe_ = {w: med(((st == 1) | (st == 2)) & (t >= t0_)) for w, t0_ in (("init", 110.0), ("bias", 125.0))}
    assert abs(acc_["init"] - exe_["init"]) > 1e-3
    assert R.selfcheck_series(sd_, dict(hdr, rho=acc_), dict(init=dict(), bias=dict()), 1.0)["rel_rho"] < 1e-5 and R.selfcheck_series(sd_, dict(hdr, rho=exe_), dict(init=dict(), bias=dict()), 1.0)["rel_rho"] > 1e-4


def test_seq_parameters_date_reference_and_run_statistics():
    rng = np.random.default_rng(4)
    seqs = []
    for i in range(6):
        y = rng.chisquare(2, 120) * 0.6
        seqs.append(dict(t=np.arange(120.0), y_pos=y, y_vel=y * 2, y_pj=y * 3, j_en=y / 1.09, j_full=y, z_E=y, z_N=y, t_stat0=0.0, t_eff0=60.0, t0=-300.0))
    p = R.seq_cal_params(seqs, "init")
    allp = np.concatenate([s["y_pos"] for s in seqs])
    assert p["pos"] == (pytest.approx(allp.mean()), pytest.approx(allp.std(ddof=1))) and p["vel"][0] == pytest.approx(2 * allp.mean())
    pb = R.seq_cal_params(seqs, "bias")                                                   # window 'bias' keeps t >= t_eff0 only
    assert pb["pos"][0] == pytest.approx(np.concatenate([s["y_pos"][60:] for s in seqs]).mean())
    ds = R.seq_date_sums([(0, seqs[0]), (0, seqs[1]), (1, seqs[2])], "init")
    assert ds[0] == (pytest.approx(seqs[0]["y_pos"].sum() + seqs[1]["y_pos"].sum()), 240) and ds[1][1] == 120
    st = R.seq_run_stats(seqs[0], "init", p, date_ref=1.0)
    y = seqs[0]["y_pos"]
    assert st["c1|0.02|pos"] == pytest.approx(R.cusum_max(y, p["pos"][0], 0.02 * p["pos"][1], "up"))
    assert st["c1d|0.02|pos"] == pytest.approx(R.cusum_max(y, 1.0, 0.02 * p["pos"][1], "up"))                  # c1-d: mu0 = the date reference
    assert st["c3|60|pos"] == pytest.approx(R.window_means(y, 60).max()) and st["c3dn|30|pos"] == pytest.approx(R.window_means(y, 30).min())
    assert st["c3d|60|pos"] == pytest.approx(R.window_means(y, 60).max() - 1.0)
    assert np.isnan(st["c3|300|pos"])                                                                           # 120 updates < N = 300: excluded
    assert st["c2|0.1|vel"] == pytest.approx(R.cusum_max(seqs[0]["y_vel"], p["vel"][0], 0.1 * p["vel"][1], "dn"))
    assert np.isnan(R.seq_run_stats(seqs[0], "init", p, None)["c1d|0.02|pos"])


def test_x1_reference_segment_cusum_and_two_segment_difference():
    n = 400
    t = 1000.0 + 3.0 * np.arange(n)                       # t0 = 0 -> reference t < 800, monitoring t >= 860
    y = np.where(t >= 860.0, 1.5, 1.0)
    seq = dict(t=t, y_pos=y.copy(), y_vel=y * 2, y_pj=y, j_en=y, j_full=y, z_E=y, z_N=y, t_stat0=1000.0, t_eff0=1360.0, t0=0.0)
    seg = R.x1_segments(dict(seq, t=np.array([799.0, 800.0, 859.0, 860.0, 900.0]), y_pos=np.arange(5.0), y_vel=np.arange(5.0), y_pj=np.arange(5.0), j_en=np.arange(5.0), j_full=np.arange(5.0), z_E=np.arange(5.0), z_N=np.arange(5.0)))
    assert seg[0]["y_pos"].tolist() == [0.0] and seg[1]["y_pos"].tolist() == [3.0, 4.0]                           # ref: t < t0+800 ; monitor: t >= t0+860 (the ramp is dropped)
    # reference segment [1000, 800) is empty with t0 = 0 -> not enough reference -> NaN
    assert np.isnan(R.x1_run_stats(seq, dict(pos=(1.0, 0.5), vel=(2.0, 1.0)))["c4b|pos"])
    t0 = 1000.0 - 600.0                                   # t0 = 400: reference [t_stat0=1000, 1200) -> 67 updates (< 120) ; shrink t_stat0 so that the reference has 150 updates
    tt = 400.0 + 130.0 + 3.0 * np.arange(500)             # starts at t0 + 130, step 3 s
    yy = np.where(tt >= 400.0 + 860.0, 2.0, 1.0)
    seq2 = dict(t=tt, y_pos=yy, y_vel=yy, y_pj=yy, j_en=yy, j_full=yy, z_E=yy, z_N=yy, t_stat0=tt[0], t_eff0=1260.0, t0=400.0)
    ref_n = int((tt < 1200.0).sum()); mon_n = int((tt >= 1260.0).sum())
    assert ref_n >= 120
    st = R.x1_run_stats(seq2, dict(pos=(1.0, 0.5), vel=(1.0, 0.5)))
    assert st["c4b|pos"] == pytest.approx(1.0)                                              # monitoring mean 2.0 - reference mean 1.0
    assert st["c4a|0.02|pos"] == pytest.approx(mon_n * (2.0 - 1.0 - 0.02 * 0.5))           # kappa = c sigma0 ; run-own reference mean 1.0
    short = dict(seq2, t=tt[(tt >= 400 + 130 + 3 * 250)], y_pos=yy[tt >= 400 + 130 + 3 * 250], y_vel=yy[tt >= 400 + 130 + 3 * 250], y_pj=yy[tt >= 400 + 130 + 3 * 250],
                 j_en=yy[tt >= 400 + 130 + 3 * 250], j_full=yy[tt >= 400 + 130 + 3 * 250], z_E=yy[tt >= 400 + 130 + 3 * 250], z_N=yy[tt >= 400 + 130 + 3 * 250])
    assert np.isnan(R.x1_run_stats(short, dict(pos=(1.0, 0.5), vel=(1.0, 0.5)))["c4b|pos"])      # reference < 120 updates -> excluded
    # verdict table
    assert R.x1_verdict(False, True, 0.9, 0.9) == "INCONCLUSIVE" and R.x1_verdict(True, False, 0.9, 0.9) == "INCONCLUSIVE"
    assert R.x1_verdict(True, True, 0.1, 0.4).startswith("SEQUENTIAL") and R.x1_verdict(True, True, 0.39, 0.1).startswith("NOT DETECTED")


def test_fork_matching_by_t_abs_growth_and_log_slope():
    from coast.c2 import FORK_COLS
    cols = list(FORK_COLS) + list(R.FORK_EXTRA_COLS); ix = {c: i for i, c in enumerate(cols)}
    def arr(tabs, err_scale):
        a = np.full((len(tabs), len(cols)), np.nan); a[:, ix["t_abs"]] = tabs
        for T in R.KEEP_T:
            a[:, ix[f"err{T}"]] = err_scale * T; a[:, ix[f"trP{T}"]] = 4.0 * T ** 2
        return a
    base = arr([1000.0, 1060.0, 1120.0], 1.0)
    fault = arr([1000.0 + 0.0019, 1060.0 + 0.0021, 1120.0], 2.0)                   # |dt| < 0.002 matches, 0.0021 does not
    i_f, i_b = R.fork_pairs(fault, base, cols)
    assert i_f.tolist() == [0, 2] and i_b.tolist() == [0, 2]
    g = R.fork_growth_world(fault, base, cols)
    assert g["n_match"] == 2 and g["d_err2"][10] == pytest.approx((2 * 10) ** 2 - (1 * 10) ** 2) and g["ratio_fault"][10] == pytest.approx(4 * 100 / (20 ** 2))
    # a delay fault shifts the relative t by the delay, but t_abs = t + tt0 pairs the forks (the per-run 'tt0' difference does not matter)
    fault_delay = arr([1000.0, 1060.0, 1120.0], 3.0); fault_delay[:, ix["t"]] = [-0.5, 59.5, 119.5]; base_t = base.copy(); base_t[:, ix["t"]] = [0.0, 60.0, 120.0]
    assert R.fork_pairs(fault_delay, base_t, cols)[0].tolist() == [0, 1, 2]
    assert R.fork_pairs(fault, base[:0], cols)[0].tolist() == []
    # log-slope: Delta err^2 = c T^2 -> slope 2 ; not estimable when any value <= 0
    Ts = R.SLOPE_TS
    assert R.loglog_slope(Ts, [3 * T ** 2 for T in Ts]) == pytest.approx(2.0)
    assert np.isnan(R.loglog_slope(Ts, [1, 2, -3, 4, 5, 6])) and np.isnan(R.loglog_slope(Ts, [1, 2, 0, 4, 5, 6]))
    # growth_summary: drive-cluster, the share of non-estimable resamples is reported, interval from the estimable ones
    nD = 3; rng = np.random.default_rng(0); per = {}
    for T in R.KEEP_T:
        d = np.repeat(np.arange(nD), 4); per[T] = R.Vec(d, np.zeros(12, int), np.zeros(12, int), 3 * T ** 2 + rng.normal(0, 1, 12) * (T < 5) + (rng.normal(0, 400, 12) if T == 10 else 0))
    gs = R.growth_summary(per, nD, 7, 3, B=200)
    assert set(gs["T"]) == set(R.KEEP_T) and 0.0 <= gs["slope_not_estimable"] <= 1.0 and gs["T"][30]["median"] == pytest.approx(np.nanmedian(R.drive_mean_vec(per[30], nD)[0]))


def test_v3_baseline_gate():
    runs = []
    for d in "AB":
        for s in range(3009, 3013):
            runs.append(mkrun(d, s, "base", nis=1.27, cov={30: 0.92}))
    idx = R.RunIndex(runs, dict(fault=(), cal=tuple(range(3009, 3013)), val=()))
    v = R.v3_baseline(idx)
    assert v["ok"] and v["cov30"] == pytest.approx(0.92) and v["nis"] == pytest.approx(1.27) and v["init_rate"] == 1.0
    runs[0] = mkrun("A", 3009, "base", nis=1.27, cov={30: 0.92}, accepted=False)
    assert not R.v3_baseline(R.RunIndex(runs, dict(fault=(), cal=tuple(range(3009, 3013)), val=())))["init_ok"]        # 7/8 = 0.875 < 0.95
    bad = [mkrun(r["drive"], r["seed"], "base", nis=3.5, cov={30: 0.5}) for r in runs]
    vb = R.v3_baseline(R.RunIndex(bad, dict(fault=(), cal=tuple(range(3009, 3013)), val=())))
    assert not vb["ok"] and not vb["cov30_ok"] and not vb["nis_ok"]
    assert R.p9_verdict(dict(cov30=0.923, nis=1.27))["verdict"] == "REPRODUCED" and R.p9_verdict(dict(cov30=0.87, nis=1.27))["verdict"].startswith("NOT") and R.p9_verdict(dict(cov30=0.92, nis=1.5))["verdict"].startswith("NOT")


def test_drop_one_f_matches_the_balanced_two_way_anova():
    rng = np.random.default_rng(7); a = np.repeat(np.arange(4), 3); b = np.tile(np.arange(3), 4)
    y = 0.5 * a + 1.0 * (b == 2) + rng.normal(0, 0.1, 12)
    res = R.drop_one_F(y, dict(drive=a, donor=b), "donor")
    # balanced: SS_donor from the marginal means, SS_error from the additive model
    gm = y.mean(); ss_b = 4 * sum((y[b == k].mean() - gm) ** 2 for k in range(3))
    fitted = np.array([y[a == i].mean() + y[b == j].mean() - gm for i, j in zip(a, b)]); sse = ((y - fitted) ** 2).sum()
    assert res["df1"] == 2 and res["df2"] == 12 - 1 - 3 - 2 and res["F"] == pytest.approx((ss_b / 2) / (sse / res["df2"]), rel=1e-9)
    assert res["p"] == pytest.approx(R._st.f.sf(res["F"], 2, res["df2"]))
    # a pure donor effect is detected, a null one is not
    y2 = 2.0 * (b == 1) + rng.normal(0, 0.05, 12); assert R.drop_one_F(y2, dict(drive=a, donor=b), "donor")["p"] < 1e-3
    y3 = 3.0 * (a == 2) + rng.normal(0, 0.05, 12); assert R.drop_one_F(y3, dict(drive=a, donor=b), "donor")["p"] > 0.01


def test_classification_stability_matches_the_run1_script_and_within_donor_helpers_match_c2_supp():
    import taxonomy_sensitivity as TS
    import c2_supp_lib as S
    import c2_detectors_lib as D
    rng = np.random.default_rng(1)
    for _ in range(200):
        delta, p1, p2 = rng.uniform(-0.3, 0.1), rng.uniform(0, 1), rng.uniform(0, 1)
        asg, modal, n_modal, n_total, status = TS.stability(delta, p1, p2)
        assert (modal, n_modal, n_total, status) == R.stability(delta, p1, p2)
    assert R.quadrant(-0.10, 0.4, -0.10, 0.4) == "harmful & visible" == TS.classify(-0.10, 0.4, -0.10, 0.4)         # ties belong to 'harmful' and 'visible'
    runs = [(f"d{i % 3}", f"2020-0{1 + i % 2}-01", float(rng.normal())) for i in range(30)]
    a, b = R.within_donor_pair_diffs(runs), S.within_donor_pair_diffs(runs)
    assert set(a) == set(b) and all(a[k] == pytest.approx(b[k]) for k in a)
    z = rng.normal(size=(2, 80)); t = np.cumsum(rng.choice([1.0, 1.0, 2.0], 80))
    assert R.lag1_autocorr(z[0], z[1], t) == pytest.approx(S.lag1_autocorr(z[0], z[1], t)) and R.lb_innov(z[0], z[1]) == pytest.approx(D.lb_innov(z[0], z[1]))


def test_h1_and_p_row_decisions():
    def tests(rej_levels):
        out = []
        for T in (10, 30):
            for lb in R.TOP_LEVELS:
                out.append(dict(label=lb, T=T, mean=-0.2, reject=(lb, T) in rej_levels))
        return out
    r8 = set(R.H1_RUN1_REJECTED)
    v = R.h1_verdict(tests(r8)); assert v["n_reproduced"] == 8 and v["verdict"] == "REPRODUCED" and v["newly_rejected"] == []
    lost = set(list(r8)[:1]); v = R.h1_verdict(tests(r8 - lost)); assert v["n_reproduced"] == 7 and v["verdict"] == "REPRODUCED" and v["lost"] == list(lost)             # one tolerated
    v = R.h1_verdict(tests(set(list(r8)[2:]))); assert v["n_reproduced"] == 6 and v["verdict"] == "NOT REPRODUCED"
    v = R.h1_verdict(tests(r8 | {("delay:0.5", 10)})); assert v["newly_rejected"] == [("delay:0.5", 10)] and v["verdict"] == "REPRODUCED"                              # new rejections do not fail
    assert R.p1_verdict({lb: i for lb, i in zip(R.H2_LEVELS, [True] * 6 + [False])})["verdict"] == "REPRODUCED"
    assert R.p1_verdict({lb: i for lb, i in zip(R.H2_LEVELS, [True] * 5 + [False] * 2)})["verdict"] == "NOT REPRODUCED"
    mk = lambda lb, T, mean, rej: dict(label=lb, T=T, mean=mean, reject=rej)
    t5 = [mk("lever:16", 10, -.8, True), mk("lever:16", 30, -.04, False), mk("offset:16", 10, -.8, True), mk("offset:16", 30, -.03, False)]
    assert R.p5_verdict(t5)["verdict"] == "REPRODUCED"
    t5[1] = mk("lever:16", 30, -.11, True); assert R.p5_verdict(t5)["verdict"] == "NOT REPRODUCED"
    pw_low = {lb: 0.05 for lb in R.H2_LEVELS}
    assert R.p2_verdict(pw_low, True)["verdict"] == "REPRODUCED" and R.p2_verdict(dict(pw_low, **{"qscale:0.1": 0.4}), True)["verdict"] == "NOT REPRODUCED" and R.p2_verdict(pw_low, False)["verdict"].startswith("INVALID")
    hi = {"rscale:1.5": 0.9, "rscale:2.5": 1.0, "rscale:4": 1.0}
    assert R.p3_verdict(hi, hi, True, True)["verdict"] == "REPRODUCED" and R.p3_verdict(hi, dict(hi, **{"rscale:1.5": 0.79}), True, True)["verdict"] == "NOT REPRODUCED" and R.p3_verdict(hi, hi, False, True)["verdict"].startswith("INVALID")
    assert R.p8_verdict(0.44, 0.03, True)["verdict"] == "REPRODUCED" and R.p8_verdict(0.39, 0.03, True)["verdict"] == "NOT REPRODUCED" and R.p8_verdict(0.44, -0.11, True)["verdict"] == "NOT REPRODUCED" and R.p8_verdict(0.5, 0.0, False)["verdict"].startswith("INVALID")
    assert R.p4_verdict(dict(hi=-0.01))["verdict"].startswith("NOT REPRODUCED") and R.p4_verdict(dict(hi=0.0))["verdict"].startswith("REPRODUCED")
    assert R.p4_verdict(dict(hi=np.nan))["verdict"].startswith("NOT AVAILABLE") and R.p4_verdict(dict(hi=np.nan))["prediction_supported"] is None and R.p4_verdict({})["verdict"].startswith("NOT AVAILABLE")      # F2 not estimable is not a reproduction
    cases = {k: (-0.2 if k[1] == 10 else -0.2, 0.0, 0.0) for k in R.P6_RUN1_STABLE_HI}                                       # harmful and invisible under every setting -> stable H-I
    assert R.p6_verdict(cases)["n_keep"] == 15 and R.p6_verdict(cases)["verdict"] == "REPRODUCED"
    cases2 = dict(cases); 
    for k in list(R.P6_RUN1_STABLE_HI)[:4]:
        cases2[k] = (-0.2, 0.7, 0.7)                                                                                           # visible -> no longer H-I
    assert R.p6_verdict(cases2)["n_keep"] == 11 and R.p6_verdict(cases2)["verdict"] == "NOT REPRODUCED"


def test_h2_level_and_family_decision_table_including_v4_and_robustness_branches():
    # all three conditions -> HI
    ok = R.h2_level(-0.2, True, True, 0.30, 0.35, True, True); assert ok["HI"] and ok["state"] == "HI" and ok["iii"] is True
    assert not R.h2_level(-0.09, True, True, 0.3, 0.3, True, True)["HI"]                       # (i): point estimate must be <= -0.10 ...
    assert not R.h2_level(-0.2, False, True, 0.3, 0.3, True, True)["HI"]                       # ... and Holm-rejected
    assert not R.h2_level(-0.2, True, False, 0.3, 0.3, True, True)["HI"]                       # (ii) the d interval
    n10 = R.h2_level(-0.2, True, True, 0.30, 0.40, True, True)                                  # nominal-10 % version at 0.40 -> 'seen' side -> (iii) fails although the main bound passes
    assert n10["iii"] is False and not n10["HI"]
    assert not R.h2_level(-0.2, True, True, 0.40, 0.2, True, True)["iii"]                       # main bound exactly 0.4 is the seen side
    v4f = R.h2_level(-0.2, True, True, 0.1, 0.1, False, True)                                   # V4 failed: (iii) not judged, level cannot be HI, (i)(ii) still reported
    assert v4f["iii"] is None and not v4f["HI"] and v4f["i"] and v4f["ii"] and "V4" in v4f["state"]
    v5f = R.h2_level(-0.2, True, True, 0.1, 0.1, True, False); assert not v5f["HI"] and "V5" in v5f["state"]
    # exhaustive truth table: HI iff all of (i), (ii), (iii is True), V5
    import itertools
    for i_, ii_, iii_, v4_, v5_ in itertools.product([True, False], [True, False], [0.3, 0.5], [True, False], [True, False]):
        r = R.h2_level(-0.2 if i_ else 0.0, i_, ii_, iii_, iii_, v4_, v5_)
        assert r["HI"] == (i_ and ii_ and iii_ < 0.4 and v4_ and v5_)
    lv = {lb: dict(HI=True) for lb in R.H2_LEVELS}
    fam = R.h2_families(lv); assert fam["headline"] and fam["n_HI"] == 7 and not fam["not_confirmed"]
    lv["qscale:0.1"] = dict(HI=False)
    fam = R.h2_families(lv); assert not fam["headline"] and fam["not_confirmed"] == ["Q too small"] and set(fam["confirmed"]) == {"bias drift", "IMU gap", "delay"} and fam["n_HI"] == 6
    lv["gap:2"] = dict(HI=False); lv["gap:4"] = dict(HI=True)
    assert "IMU gap" in R.h2_families(lv)["not_confirmed"]                                      # a family needs ALL its levels


def test_h3_h5_side_agreement_h4_and_vote_decisions():
    pw = {lb: (0.6 if v >= 0.4 else 0.0) for lb, v in R.H3_RUN1.items()}
    assert R.h3_verdict(pw, True)["verdict"] == "REPRODUCED" and R.h3_verdict(pw, True)["n_same"] == 12
    pw2 = dict(pw, **{"delay:0.5": 0.4}); pw2["offset:16"] = 0.5
    assert R.h3_verdict(pw2, True)["n_same"] == 10 and R.h3_verdict(pw2, True)["verdict"] == "NOT REPRODUCED"                        # exactly 0.4 is the seen side
    assert R.h3_verdict(dict(pw, **{"delay:0.5": 0.4}), True)["n_same"] == 11 and R.h3_verdict(dict(pw, **{"delay:0.5": 0.4}), True)["verdict"] == "REPRODUCED"
    assert R.h3_verdict(pw, False)["verdict"].startswith("INVALID")
    p5 = {lb: (0.9 if v >= 0.4 else 0.1) for lb, v in R.H5_RUN1.items()}
    assert R.h5_verdict(p5, True)["verdict"] == "HOLDS"
    p5b = dict(p5, **{"biasdrift:6": 0.5, "delay:0.5": 0.3}); assert R.h5_verdict(p5b, True)["n_same"] == 9 and R.h5_verdict(p5b, True)["verdict"] == "HOLDS"            # two tolerated
    p5c = dict(p5b, **{"gap:2": 0.1}); assert R.h5_verdict(p5c, True)["n_same"] == 8 and R.h5_verdict(p5c, True)["verdict"] == "DOES NOT HOLD"
    assert R.h5_verdict(p5, False)["verdict"].startswith("INVALID") and "V4" in R.h5_verdict(p5, False)["verdict"]
    # H4: n_seq counts only statistics that passed V4 in the level's own window; neither passed -> inconclusive
    seen = {lb: 0.5 for lb in R.H2_LEVELS}; none = {lb: 0.0 for lb in R.H2_LEVELS}
    ok = {(s, w): True for s in ("c1", "c3") for w in ("init", "bias")}
    assert R.n_seq(dict(c1=seen, c3=none), ok) == (7, "ok", []) and R.n_seq(dict(c1=none, c3=none), ok) == (0, "ok", [])
    assert R.n_seq(dict(c1=seen, c3=seen), {k: False for k in ok}) == (None, "inconclusive", list(R.H2_LEVELS))
    only_c3 = dict(ok); only_c3[("c1", "init")] = only_c3[("c1", "bias")] = False
    assert R.n_seq(dict(c1=seen, c3=none), only_c3) == (0, "ok", [])                           # c1 would detect 7 but did not pass V4 -> not counted; c3 is valid everywhere
    both_bias_bad = dict(ok); both_bias_bad[("c1", "bias")] = both_bias_bad[("c3", "bias")] = False
    n_, st_, nj_ = R.n_seq(dict(c1=none, c3=none), both_bias_bad)
    assert (n_, st_) == (0, "ok") and nj_ == ["biasdrift:6", "biasdrift:16"]                  # the two bias-window levels have NO valid statistic: not judged, out of the denominator
    v_ = R.h4_verdict(n_, st_, nj_)
    assert v_.startswith("INCONCLUSIVE") and "biasdrift:6" in v_ and "5 levels" in v_ and "NOT DETECTED" not in v_ and "not detected'" in v_    # never 'not detected' for those levels
    assert R.h4_verdict(4, "ok", nj_).startswith("SEQUENCE DETECTS") and R.n_seq(dict(c1=seen, c3=none), both_bias_bad)[0] == 5
    bias_one = dict(ok); bias_one[("c1", "bias")] = False
    assert R.n_seq(dict(c1=seen, c3=none), bias_one)[2] == []                                  # one valid statistic in the window is enough to judge the level
    assert R.h4_verdict(None, "inconclusive", list(R.H2_LEVELS)).startswith("INCONCLUSIVE") and R.h4_verdict(0, "ok").startswith("NOT DETECTED") and R.h4_verdict(3, "ok").startswith("PARTIAL") \
        and R.h4_verdict(4, "ok").startswith("SEQUENCE DETECTS")
    # H8 / H9 votes (minimum |delta d| 0.05, whole interval on one side), exhaustive over 3^5 patterns for H8
    import itertools
    lv8 = list(R.H8_LEVELS)
    for pat in itertools.product(("pos", "neg", "zero"), repeat=5):
        dd = {}
        for lb, p in zip(lv8, pat):
            dd[lb] = {"pos": (0.3, 0.1, 0.5), "neg": (-0.3, -0.5, -0.1), "zero": (0.3, -0.1, 0.5)}[p]
        v = R.h8_verdict(dd); npos, nneg = pat.count("pos"), pat.count("neg")
        assert v["n_pos"] == npos and v["n_neg"] == nneg
        assert v["verdict"] == ("REFUTED" if npos >= 4 else ("SUPPORTED" if nneg >= 4 else "NO CONSISTENT DIRECTION"))
    small = {lb: (0.04, 0.01, 0.07) for lb in lv8}; assert R.h8_verdict(small)["verdict"] == "NO CONSISTENT DIRECTION"         # below the minimum magnitude: no vote
    assert R.h8_verdict({lb: (0.05, 0.001, 0.1) for lb in lv8})["verdict"] == "REFUTED"                                        # |delta d| = 0.05 is enough
    d9 = {lb: (0.2, 0.1, 0.3) for lb in R.H2_LEVELS}; assert R.h9_verdict(d9)["verdict"] == "MORE SENSITIVE"
    d9b = {lb: ((0.2, 0.1, 0.3) if i < 4 else (-0.2, -0.3, -0.1)) for i, lb in enumerate(R.H2_LEVELS)}
    assert R.h9_verdict(d9b)["verdict"] == "NO CONSISTENT DIRECTION"                                                           # 4 + 3: neither reaches 5
    d9c = {lb: ((0.2, 0.1, 0.3) if i < 2 else (-0.2, -0.3, -0.1)) for i, lb in enumerate(R.H2_LEVELS)}; assert R.h9_verdict(d9c)["verdict"] == "BLUNTER"


def test_v5_gate_and_jsonable_and_wording_check():
    dl = {lb: 0.5 for lb in R.POS_CONTROL_D}; ap = {lb: 0.9 for lb in R.POS_CONTROL_A}
    assert R.v5_gate(dl, ap)["ok"] and not R.v5_gate(dict(dl, **{"lever:8": 0.2}), ap)["d_ok"] and not R.v5_gate(dl, dict(ap, **{"rscale:4": 0.79}))["a_ok"] and R.v5_gate(dl, dict(ap, **{"rscale:4": 0.8}))["a_ok"]
    j = R.jsonable({("a", 1): np.float64("nan"), "b": (np.int64(2), np.array([1.0, np.inf])), "c": {np.bool_(True)}})
    assert j == {"a|1": None, "b": [2, [1.0, None]], "c": [True]}
    json.dumps(j)
    assert A.check_wording("this is an independent replication") == ["independent replication"] and A.check_wording("Validation group") == ["validation"] and A.check_wording("all clear") == []


# =============================================================================================== LAYER 2: the run-1 data (known values)
@pytest.fixture(scope="module")
def run1():
    runs = A.load_run1(RUN1_DIR, VELNIS if VELNIS.exists() else None)
    idx = R.RunIndex(runs, A.RUN1_SEEDS)
    return idx, A.Ctx(idx, 0, lambda *a, **k: None)


def _parse_report_table(section_start, section_end, ncols):
    txt = (ROOT / "runs/c2_formal_20261025/report_auto.md").read_text().split(section_start)[1].split(section_end)[0]
    rows = {}
    for l in txt.splitlines():
        if l.startswith("| ") and not l.startswith("| cell") and not l.startswith("|---") and len(l.split("|")) > ncols:
            c = [x.strip() for x in l.strip("|").split("|")]
            rows[c[0]] = c
    return rows


def _pw(s):
    return 0.0 if s.startswith("0 (") else float(s)


@needs_run1
def test_run1_sigma_ref_and_the_two_delta_nis_columns(run1):
    idx, ctx = run1
    cal = ctx.vec("base", "cal", "cal", "nis", "init"); fb = ctx.vec("base", "cal", "fault", "nis", "init"); allb = ctx.vec("base", "cal", "all", "nis", "init")
    assert R.sd_ddof1(cal.x) == pytest.approx(0.3099, abs=5e-5) and R.sd_ddof1(fb.x) == pytest.approx(0.3271, abs=5e-5) and R.sd_ddof1(allb.x) == pytest.approx(0.3179, abs=5e-5)
    assert len(cal) == 102 and len(fb) == 102 and idx.nD == 17 and idx.nG == 8 and len(idx.A3) == 204
    assert cal.x.mean() == pytest.approx(1.265, abs=5e-4)                                         # baseline-only worlds, cal: 1.265 (0.310)
    cons = ctx.vec("base", "cons", "cal", "nis", "init"); rs = ctx.vec("base", "rstar", "cal", "nis", "init")
    assert cons.x.mean() == pytest.approx(0.354, abs=5e-4) and R.sd_ddof1(cons.x) == pytest.approx(0.088, abs=5e-4) and rs.x.mean() == pytest.approx(1.993, abs=5e-4) and R.sd_ddof1(rs.x) == pytest.approx(0.024, abs=5e-4)
    for lb, v in (("biasdrift:16", 0.033), ("gap:4", 0.023), ("qscale:0.3", 0.019), ("delay:0.5", 0.002), ("qscale:0.1", 0.326), ("rscale:1.5", 1.299), ("rscale:2.5", 3.760), ("rscale:4", 6.034),
                  ("lever:8", 0.761), ("lever:16", 1.669)):
        assert R.mean_of_drive_means(ctx.paired(lb, "cal", "fault", "nis", R.window_of(lb)), idx.nD) == pytest.approx(v, abs=6e-4), lb
    # R*: mean change of L = log(R*/R) (design 3.6): +0.0195, +0.0163, +0.0040
    for lb, v in (("biasdrift:16", 0.0195), ("gap:4", 0.0163), ("delay:0.5", 0.0040)):
        assert R.mean_of_drive_means(ctx.paired(lb, "rstar", "fault", "logrv", "init"), idx.nD) == pytest.approx(v, abs=6e-4), lb


@needs_run1
def test_run1_effect_sizes_three_denominators_and_intervals(run1):
    idx, ctx = run1; nD, nG = idx.nD, idx.nG
    out = {}
    for lb in ("biasdrift:16", "gap:4", "qscale:0.3", "delay:0.5", "qscale:0.1"):
        win = R.window_of(lb)
        out[lb] = R.effect_size_full(ctx.paired(lb, "cal", "fault", "nis", win), ctx.vec("base", "cal", "cal", "nis", win), nD, nG, R.HYP_NO["d_table"], R.LEVEL_NO[lb], B=4000)
    q1 = out["qscale:0.1"]                                                                          # review: d = 1.05 [0.71, 1.53]; sigma_ref 0.310
    assert q1["d_D1"] == pytest.approx(1.05, abs=0.005) and q1["ci_D1"][0] == pytest.approx(0.71, abs=0.02) and q1["ci_D1"][1] == pytest.approx(1.53, abs=0.03) and not q1["small_D1"]
    for lb in ("biasdrift:16", "gap:4", "qscale:0.3", "delay:0.5"):
        assert out[lb]["small_D1"], lb                                                              # review: D1 'small' for the other six H2 levels
    # D2 (review calc 10): bias k=16 0.26, gap 4 s 0.19, Q x0.3 0.16, Q x0.1 2.7
    assert [round(out[lb]["d_D2"], 2) for lb in ("biasdrift:16", "gap:4", "qscale:0.3")] == [0.26, 0.19, 0.16] and out["qscale:0.1"]["d_D2"] == pytest.approx(2.7, abs=0.02)
    assert not out["biasdrift:16"]["small_D2"]                                                      # D2 interval exceeds 0.2 for bias k=16
    # D3 (design: dz 0.9, 0.5, 0.3, 0.1)
    assert [round(out[lb]["D3"]["dz"], 1) for lb in ("biasdrift:16", "gap:4", "qscale:0.3", "delay:0.5")] == [0.9, 0.5, 0.3, 0.1]
    # donor-date cluster interval of bias k=16 (review calc 10: [0.076, 0.191])
    assert out["biasdrift:16"]["ci_D1_donor"][0] == pytest.approx(0.076, abs=0.006) and out["biasdrift:16"]["ci_D1_donor"][1] == pytest.approx(0.191, abs=0.012)
    assert out["biasdrift:16"]["sigma_D2"] == pytest.approx(0.126, abs=0.002)                       # within-donor pooled SD, bias window (review: 0.126)


@needs_run1
def test_run1_all_38_levels_against_report_auto(run1):
    idx, ctx = run1; nD = idx.nD
    ref = _parse_report_table("## 3. R = calibrated", "## 4. R conservative", 14)
    ref = {k: v for k, v in ref.items() if k in R.GRID_LEVELS}; assert len(ref) == 38
    rec = A.recipe_seeds(idx); all12 = tuple(idx.cfg["fault"]) + tuple(idx.cfg["cal"])
    for lb in R.GRID_LEVELS:
        win = R.window_of(lb); c = ref[lb]
        d10 = float(np.nanmean(R.delta_drive_means(idx.delta_cov(lb, "cal", 10, "fault")))); d30 = float(np.nanmean(R.delta_drive_means(idx.delta_cov(lb, "cal", 30, "fault"))))
        dn = R.mean_of_drive_means(ctx.paired(lb, "cal", "fault", "nis", win), nD)
        b12 = R.paired_eval(R.seed_pair_diff_vec(ctx.vec("base", "cal", all12, "nis", win)), R.empty_vec(), ctx.paired(lb, "cal", "fault", "nis", win), nD, "two", 0.05)["power"]
        a204 = R.unpaired_eval(ctx.vec("base", "cal", all12, "nis", win), R.empty_vec(), ctx.vec(lb, "cal", "fault", "nis", win), nD, "two", 0.05)["power"]
        assert (d10, d30, dn) == (pytest.approx(float(c[2].split()[0]), abs=6e-4), pytest.approx(float(c[3].split()[0]), abs=6e-4), pytest.approx(float(c[5]), abs=6e-4)), lb
        assert b12 == pytest.approx(_pw(c[7]), abs=0.0051) and a204 == pytest.approx(_pw(c[12]), abs=0.0051), lb          # PAIRED NIS two / abs NIS two columns
    # Table 4 of the article: lever 16 m 0.54, R x4 1.00, Q x0.1 0.07, the other nine 0.00 (paired, 12-seed thresholds)
    t4 = {lb: R.paired_eval(R.seed_pair_diff_vec(ctx.vec("base", "cal", rec, "nis", R.window_of(lb))), R.empty_vec(), ctx.paired(lb, "cal", "fault", "nis", R.window_of(lb)), idx.nD, "two", 0.05)["power"] for lb in R.H3_RUN1}
    assert t4["lever:16"] == pytest.approx(0.54, abs=0.005) and t4["rscale:4"] == pytest.approx(1.0) and t4["qscale:0.1"] == pytest.approx(0.07, abs=0.005)
    assert all(v == 0.0 for lb, v in t4.items() if lb not in ("lever:16", "rscale:4", "qscale:0.1"))
    assert R.h3_verdict(t4, True)["n_same"] == 12 and all(R.seen_side(t4[lb]) == R.seen_side(R.H3_RUN1[lb]) for lb in t4)


@needs_run1
def test_run1_h1_twenty_harm_tests_and_h2_condition_i(run1):
    idx, ctx = run1
    t1 = R.delta_tests(idx, [(lb, T) for T in (10, 30) for lb in R.TOP_LEVELS])
    got = {(t["label"], t["T"]) for t in t1 if t["reject"]}
    assert got == set(R.H1_RUN1_REJECTED) and len(got) == 8                                         # the 8 rejected hypotheses of run 1
    assert R.h1_verdict(t1)["verdict"] == "REPRODUCED" and R.h1_verdict(t1)["n_reproduced"] == 8
    txt = (ROOT / "runs/c2_formal_20261025/report_auto.md").read_text().split("## 6. Pre-registered co-primary family F1")[1].split("## 6b.")[0]
    n = 0
    for l in txt.splitlines():
        if l.startswith("| ") and "n=" in l:
            c = [x.strip() for x in l.strip("|").split("|")]; lb = c[0].split(" ")[0]; T = int(c[1])
            t = [x for x in t1 if x["label"] == lb and x["T"] == T][0]; n += 1
            assert t["mean"] == pytest.approx(float(c[2]), abs=6e-4) and t["se"] == pytest.approx(float(c[3]), abs=6e-4) and t["p_holm"] == pytest.approx(float(c[6]), abs=6e-4)
            assert t["reject"] == (c[7] == "YES")
    assert n == 20
    t2 = R.delta_tests(idx, [(lb, 30) for lb in R.H2_LEVELS])                                       # Holm m = 7; delay 0.5 s corrected p 0.024 (review calc 1); all seven (i) hold
    assert all(t["reject"] and t["mean"] <= R.HARM for t in t2) and [t for t in t2 if t["label"] == "delay:0.5"][0]["p_holm"] == pytest.approx(0.0244, abs=5e-4)
    t_d = [t for t in t1 if t["label"] == "delay:0.5"]
    assert [t["p_holm"] for t in t_d] == pytest.approx([0.0795, 0.2689], abs=1e-3)                  # review 1.2: Holm p of delay 0.5 s in the 20-family
    # R2-style donor-cluster interval of Delta_30 exists and is wider than nothing
    v = R.delta_cov_vec(idx, "biasdrift:16", "cal", 30); lo, hi = R.delta_cov_donor_ci(v, idx.nD, idx.nG, 1, 28, B=1000)
    assert lo < v.x.mean() < hi


@needs_run1
def test_run1_detector_a_false_alarm_upper_bound_recalibrated_and_unpaired_speed_power(run1):
    idx, ctx = run1; nD = idx.nD
    for lb, ub in (("delay:0.5", 0.098), ("qscale:0.1", 0.343)):                                    # review calc 1: recalibrated one-sided upper bounds
        win = R.window_of(lb)
        e = R.unpaired_eval(ctx.vec("base", "cal", "cal", "nis", win), ctx.vec("base", "cal", "fault", "nis", win), ctx.vec(lb, "cal", "fault", "nis", win), nD, "two", 0.05, hyp=R.HYP_NO["det_a"], level_no=R.LEVEL_NO[lb], B=10000)
        assert e["ub95"] == pytest.approx(ub, abs=0.01) and e["fa"] == pytest.approx(3 / 102)         # review: A -> B false-alarm rate 0.029 (3 of 102)
    # fixed-threshold bound for delay 0.5 s: review 0.059 (not re-calibrated); the difference is the reason for design 4.0 item 5
    win = "init"; cal = ctx.vec("base", "cal", "cal", "nis", win); fa = ctx.vec("delay:0.5", "cal", "fault", "nis", win)
    thr = R.quantile_thresholds(cal.x, 0.05); rej = R.Vec(fa.d, fa.s, fa.g, R.rejects(fa.x, thr, "two").astype(float)); M = R.count_matrix(np.random.default_rng(1).integers(0, nD, (10000, nD)), nD)
    assert R.upper95(R.boot_num(rej, M)) == pytest.approx(0.059, abs=0.01)
    # unpaired speed NIS (review calc 5)
    for lb, v in (("gap:4", 1.0), ("biasdrift:16", 1.0), ("qscale:0.1", 1.0), ("qscale:0.3", 0.61), ("delay:0.5", 0.40), ("gap:2", 0.21), ("biasdrift:6", 0.07)):
        win = R.window_of(lb)
        p = R.unpaired_eval(ctx.vec("base", "cal", "cal", "nisv", win), R.empty_vec(), ctx.vec(lb, "cal", "fault", "nisv", win), nD, "up", 0.05)["power"]
        assert p == pytest.approx(v, abs=0.006), lb


@needs_run1
@pytest.mark.skipif(not VELNIS.exists(), reason="run-1 velocity NIS file not present")
def test_run1_velocity_rule_h5_references_and_table_m1(run1):
    import csv
    idx, ctx = run1; nD = idx.nD; rec = A.recipe_seeds(idx)
    ref = {r["cell"]: (float(r["paired_two"]), float(r["paired_up"])) for r in csv.DictReader(open(ROOT / "runs/c2_velnis_20261031/tables/power_all.csv")) if r["detector"] == "nisv_mean"}
    d6 = {}
    for lb in R.GRID_LEVELS:
        win = R.window_of(lb)
        cal12 = R.seed_pair_diff_vec(ctx.vec("base", "cal", rec, "nisv", win)); fd = ctx.paired(lb, "cal", "fault", "nisv", win)
        two = R.paired_eval(cal12, R.empty_vec(), fd, nD, "two", 0.05)["power"]; up = R.paired_eval(cal12, R.empty_vec(), fd, nD, "up", 0.05)["power"]
        assert two == pytest.approx(ref[lb][0], abs=1e-3) and up == pytest.approx(ref[lb][1], abs=1e-3), lb             # tables/power_all.csv of the velocity-NIS analysis
        if lb in R.H5_RUN1:
            d6[lb] = R.paired_eval(R.seed_pair_diff_vec(ctx.vec("base", "cal", "cal", "nisv", win)), R.empty_vec(), fd, nD, "up", 0.05)["power"]   # 6-seed thresholds (H5 reference recipe)
    for lb, v in R.H5_RUN1.items():
        assert d6[lb] == pytest.approx(v, abs=0.006), lb                                                               # the H5 reference values (review calc 5)
    assert R.h5_verdict(d6, True)["verdict"] == "HOLDS" and R.h5_verdict(d6, True)["n_same"] == 11
    # Table M1 of the supplement (12-seed thresholds): velocity NIS 2-sided / 1-sided power; bias k=6 0.41 sits on the 0.4 convention, the recipe flips it
    m1 = {"delay:0.3": (.03, .13), "delay:0.5": (.07, .60), "gap:2": (.04, .70), "gap:4": (.16, .99), "biasdrift:3": (.02, .03), "biasdrift:6": (.04, .41), "biasdrift:16": (1.0, .99),
          "offset:16": (0.0, 0.0), "lever:16": (.02, .02), "qscale:0.3": (.08, .98)}
    for lb, (two, up) in m1.items():
        assert ref[lb][0] == pytest.approx(two, abs=0.0051) and ref[lb][1] == pytest.approx(up, abs=0.0051), lb
    # thresholds printed in the supplement: velocity NIS two-sided half-width 6.71 / one-sided 0.98 (init), 2.38 / 0.72 (bias); position NIS 0.87 / 0.78 (and run 1's half-width 0.870)
    for w, nm, hi, up in (("init", "nisv", 6.71, 0.98), ("bias", "nisv", 2.38, 0.72), ("init", "nis", 0.870, 0.78)):
        t = R.quantile_thresholds(R.seed_pair_diff_vec(ctx.vec("base", "cal", rec, nm, w)).x, 0.05)
        assert t["hi"] == pytest.approx(hi, abs=0.005) and t["up"] == pytest.approx(up, abs=0.005), (w, nm)


@needs_run1
def test_run1_classification_stability_f2_baseline_and_h8(run1):
    import csv
    idx, ctx = run1; nD = idx.nD
    levels = [lb for lb in R.LEVEL_ORDER if idx.runs_of(lb, "cal", "fault")]
    dcov = {"cal": {lb: {T: dict(mean=float(np.nanmean(R.delta_drive_means(idx.delta_cov(lb, "cal", T, "fault"))))) for T in (10, 30)} for lb in levels}}
    rec = A.section_recipe(ctx, levels, dcov)
    pw = {r["cell"]: (float(r["pooled_two"]), float(r["donor_two"])) for r in csv.DictReader(open(ROOT / "runs/c2_detectors_20261031/tables/power_all.csv")) if r["detector"] == "nis_mean"}
    assert max(abs(rec["pooled"][lb] - pw[lb][0]) for lb in R.GRID_LEVELS) < 2e-4 and max(abs(rec["donor"][lb] - pw[lb][1]) for lb in R.GRID_LEVELS) < 2e-4     # pooled / within-donor paired power
    p6 = R.p6_verdict(rec["cases"])                                                                                       # supplement Section G: 76 cases, 48 stable, 28 boundary, 15 stable H-I
    assert (p6["n_cases"], p6["n_stable"], p6["n_boundary"], p6["n_keep"]) == (76, 48, 28, 15) and p6["verdict"] == "REPRODUCED"
    t1 = R.delta_tests(idx, [(lb, T) for T in (10, 30) for lb in R.TOP_LEVELS]); rej_cls = sorted({R.CLASS_OF[t["label"]] for t in t1 if t["reject"]})
    f2, _ = A.f2_for_classes(rec, rej_cls, nboot=2000, seed=0)                                                            # run-1 call: f2_contrast(..., nboot=2000, seed=0)
    assert f2["registered"]["diff"] == pytest.approx(0.270, abs=0.0006) and f2["registered"]["lo"] == pytest.approx(0.162, abs=0.0006) and f2["registered"]["hi"] == pytest.approx(0.377, abs=0.0006)
    assert R.p4_verdict(f2["registered"])["verdict"].startswith("REPRODUCED")
    v3 = R.v3_baseline(idx)                  # run 1: 0.923 (T=30 coverage) is the value of the 102 FAULT-WORLD baselines; V3 pools all fault-free runs (204 in run 1): 0.916, NIS 1.27, init pass 1.00
    assert v3["cov30"] == pytest.approx(0.9158, abs=0.0006) and v3["nis"] == pytest.approx(1.27, abs=0.006) and v3["init_rate"] == 1.0 and v3["cov30_ok"] and v3["nis_ok"] and v3["n_runs"] == 204
    by = {}
    for r in idx.runs_of("base", "cal", "fault"):
        by.setdefault(r["drive"], []).append(r["cov"][30])
    assert np.mean([np.mean(v) for v in by.values()]) == pytest.approx(0.923, abs=0.0006)
    d8, _ = A.vote_delta_d(A.Ctx(idx, 10000, lambda *a: None), ["delay:0.5", "biasdrift:16", "gap:4"], "cons", "H8")                           # review calc 3
    assert d8["delay:0.5"][0] == pytest.approx(0.009, abs=0.0006) and d8["biasdrift:16"][0] == pytest.approx(0.449, abs=0.001) and d8["gap:4"][0] == pytest.approx(0.231, abs=0.001)
    assert d8["biasdrift:16"][1] == pytest.approx(0.33, abs=0.02) and d8["biasdrift:16"][2] == pytest.approx(0.65, abs=0.03) and d8["gap:4"][1] == pytest.approx(0.10, abs=0.02) and d8["gap:4"][2] == pytest.approx(0.41, abs=0.03)
    assert d8["delay:0.5"][1] > 0 and abs(d8["delay:0.5"][0]) < R.MIN_DELTA_D                                               # all three intervals > 0; delay 0.5 s is below the minimum magnitude


# =============================================================================================== LAYER 3: end to end on a FAKE R2 output (synthetic numbers; test use only)
E2E_B = 300
TEST_CFG = dict(fault=FAKE_CFG["fault"], cal=FAKE_CFG["cal"], val=FAKE_CFG["val"], drives=list(FAKE_CFG["drives"]))


def _analyse(path, nboot=E2E_B):
    res, txt = A.analyse_dir(path, nboot=nboot, test_cfg=TEST_CFG, run1_dir=None, log=lambda *a, **k: None)
    return res, txt


@pytest.fixture(scope="module")
def fake_nominal(tmp_path_factory):
    d = tmp_path_factory.mktemp("fake_nominal"); make_fake_output(d)
    res, txt = _analyse(d)
    return d, res, txt


def _scenario(tmp_path, effects=None, **kw):
    make_fake_output(tmp_path, effects=effects, **kw)
    return _analyse(tmp_path)


def test_e2e_cli_writes_both_outputs_and_flags_the_test_configuration(tmp_path):
    import subprocess
    make_fake_output(tmp_path / "out")
    cfgp = tmp_path / "cfg.json"; cfgp.write_text(json.dumps(TEST_CFG))
    p = subprocess.run([sys.executable, "-I", str(ROOT / "scripts/r2_analyze.py"), "--run-dir", str(tmp_path / "out"), "--test-config", str(cfgp), "--no-run1", "--nboot", "150"],
                       capture_output=True, text=True, timeout=300)
    assert p.returncode == 0, p.stderr[-2000:]
    rep, js = tmp_path / "out" / "report_r2.md", tmp_path / "out" / "result_r2.json"
    assert rep.exists() and js.exists()
    r = json.loads(js.read_text()); txt = rep.read_text()
    assert r["registered"] is False and "NOT THE REGISTERED CONFIGURATION" in txt and r["verdict_overall"] == "ANALYSED" and r["wording_violations"] == []


def test_e2e_every_gate_hypothesis_and_run1_finding_has_a_verdict(fake_nominal):
    d, res, txt = fake_nominal
    g = res["gates"]
    assert g["V0"]["ok"] and g["V2"]["ok"] and g["V3"]["ok"] and g["V5"]["ok"] and "V1" in g and "status" in g["V1"] and res["V6"]
    assert res["v4"] and all("fa" in v and "ok" in v for v in res["v4"].values())                             # V4: every detector and window has a false-alarm rate and a pass flag
    for h in ("H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8", "H9"):
        v = res["hyp"][h].get("verdict")
        assert isinstance(v, str) and v and v != "None", h
    for p in ("P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9"):
        v = res["P"][p].get("verdict")
        assert isinstance(v, str) and v and v != "None", p
    for x in ("x1", "b0", "jp", "mech", "forks", "dependence", "c0"):
        assert res[x].get("available", True), x                                                           # X1, X2, X3, X4, T growth, c0, dependence all produced
    assert res["mech"]["baseline_decomp"] and res["x1"]["verdict"] and res["b0"]["band"]
    assert A.check_wording(txt) == [] and res["wording_violations"] == []                                  # design 7 item 7: no banned phrase
    for must in ("## 1. Validity gates", "V0 completeness", "V6 donor-date effect", "H4", "X1", "H7", "Table T-R", "Delta_T", "X1 reading"):
        assert must in txt, must
    # all 38 levels appear in the d table and in the mechanism table (design 7 item 3: everything is reported whatever its outcome)
    assert all(f"| {lb} |" in txt for lb in R.GRID_LEVELS) and "| delay:0.001 |" in txt and "| biasdrift_late:16 |" in txt
    # the headline of the fixture: all four classes satisfy the rule
    h2 = res["hyp"]["H2"]; assert h2["headline"] and h2["n_HI"] == 7 and h2["verdict"].startswith("HEADLINE HOLDS")


def test_e2e_verdicts_follow_the_data_effect_size_flip(tmp_path):
    E = default_effects(); E["qscale:0.1"].update(de2=0.6)                                        # position NIS now clearly moves at Q x0.1
    res, txt = _scenario(tmp_path, E)
    lv = res["hyp"]["H2"]["levels"]
    assert lv["qscale:0.1"]["i"] and not lv["qscale:0.1"]["ii"] and lv["qscale:0.1"]["status"] == "rule_not_met"
    h2 = res["hyp"]["H2"]
    assert not h2["headline"] and h2["not_confirmed"] == ["Q too small"] and h2["headline_state"] == "DOES NOT HOLD" and h2["rule_not_met"] == ["Q too small"] and "does not hold" in txt.lower()
    assert lv["biasdrift:16"]["HI"] and lv["gap:4"]["HI"]                                          # the other levels keep their verdicts


def test_e2e_verdicts_follow_the_data_harm_flip(tmp_path):
    E = default_effects(); E["gap:4"].update(dcov={})                                              # no coverage change any more
    res, _ = _scenario(tmp_path, E)
    lv = res["hyp"]["H2"]["levels"]
    assert not lv["gap:4"]["i"] and not lv["gap:4"]["HI"] and "IMU gap" in res["hyp"]["H2"]["not_confirmed"]


def test_e2e_detector_side_flips_h3_h5_and_p2(tmp_path):
    E = default_effects()
    for lb in ("delay:0.5", "biasdrift:6", "gap:4"):
        E[lb].update(de2=2.0)                                                                       # paired position-NIS shift far above the seed-pair threshold
    res, _ = _scenario(tmp_path, E)
    assert res["hyp"]["H3"]["n_same"] <= 10 and res["hyp"]["H3"]["verdict"] == "NOT REPRODUCED"
    assert res["P"]["P2"]["verdict"] == "NOT REPRODUCED" and res["hyp"]["H2"]["levels"]["delay:0.5"]["iii"] is False


def test_e2e_h5_flips_when_the_speed_signature_disappears(tmp_path):
    E = default_effects()
    for lb in ("gap:4", "qscale:0.3", "delay:0.5", "gap:2"):
        E[lb].update(vel=1.0)
    res, _ = _scenario(tmp_path, E)
    assert res["hyp"]["H5"]["n_same"] <= 8 and res["hyp"]["H5"]["verdict"] == "DOES NOT HOLD" and res["P"]["P7"]["verdict"] == "DOES NOT HOLD"


def test_e2e_v4_failure_gives_no_h2_iii_verdict_and_h4_inconclusive(tmp_path):
    res, txt = _scenario(tmp_path, None, base_shift_val=0.45)                                       # the false-alarm check group sits on a different noise level -> thresholds invalid
    assert not res["v4"]["a|init"]["ok"] and res["v4"]["a|init"]["fa"] > 0.10
    h2 = res["hyp"]["H2"]; lv = h2["levels"]
    init_lv = [lb for lb in lv if R.window_of(lb) == "init"]
    assert all(lv[lb]["iii"] is None and not lv[lb]["HI"] and lv[lb]["status"] == "not_judged" and "V4" in lv[lb]["state"] for lb in init_lv)     # (iii) is not judged ...
    assert all(v["i"] for v in lv.values()) and lv["delay:0.5"]["ii"]                                # ... while (i) and (ii) are still reported
    # the headline is NOT 'does not hold': nothing failed the rule, the gate failed -> cannot be claimed (three-valued)
    assert h2["headline_state"] == "NOT ESTABLISHED" and not h2["headline"] and h2["rule_not_met"] == [] and h2["verdict"].startswith("HEADLINE NOT ESTABLISHED")
    assert "cannot be judged by this experiment because the validity gates" in txt and "not a negative result" in txt and "four-class headline does not hold" not in txt.lower()
    assert res["hyp"]["H4"]["verdict"].startswith("INCONCLUSIVE") and "must not be written" in res["hyp"]["H4"]["verdict"]
    assert res["P"]["P3"]["verdict"].startswith("INVALID") and res["P"]["P8"]["verdict"].startswith("INVALID") and "not judged" in txt


def test_h2_three_states_and_headline_unit():
    # (i) already failing: a V5 failure does not turn it into 'not judged'
    r = R.h2_level(-0.05, False, True, 0.1, 0.1, True, False); assert r["status"] == "rule_not_met" and "V5" not in r["state"]
    r = R.h2_level(-0.2, True, True, 0.1, 0.1, True, False); assert r["status"] == "not_judged" and "V5" in r["state"]
    r = R.h2_level(-0.2, True, True, 0.1, 0.1, False, True); assert r["status"] == "not_judged" and "V4" in r["state"] and r["iii"] is None
    r = R.h2_level(-0.2, True, True, np.nan, 0.1, True, True); assert r["status"] == "not_judged" and r["iii"] is None and "not estimable" in r["state"]      # (iii): upper bound not estimable
    r = R.h2_level(-0.2, True, True, 0.5, 0.5, True, True); assert r["status"] == "rule_not_met" and r["iii"] is False
    r = R.h2_level(-0.2, True, True, 0.1, 0.1, True, True); assert r["status"] == "HI" and r["HI"]
    mk = lambda **k: {lb: dict(status=k.get(lb, "HI"), HI=k.get(lb, "HI") == "HI") for lb in R.H2_LEVELS}
    assert R.h2_families(mk())["headline_state"] == "HOLDS"
    f = R.h2_families(mk(**{"qscale:0.1": "not_judged"}))
    assert f["headline_state"] == "NOT ESTABLISHED" and f["not_judged"] == ["Q too small"] and f["rule_not_met"] == [] and not f["headline"]
    f = R.h2_families(mk(**{"qscale:0.1": "not_judged", "gap:2": "rule_not_met"}))
    assert f["headline_state"] == "DOES NOT HOLD" and f["rule_not_met"] == ["IMU gap"] and f["not_judged"] == ["Q too small"]
    f = R.h2_families(mk(**{"gap:2": "not_judged", "gap:4": "rule_not_met"}))
    assert f["family_status"]["IMU gap"] == "rule_not_met"                                           # one level failing the rule decides the family


def test_e2e_incomplete_output_stops_after_v0(tmp_path):
    make_fake_output(tmp_path)
    victim = sorted((tmp_path / "worlds").glob("*_s3009.jsonl"))[0]
    victim.unlink()
    res, txt = _analyse(tmp_path)
    assert res["verdict_overall"] == "INCOMPLETE" and not res["gates"]["V0"]["ok"] and "hyp" not in res and "No hypothesis is evaluated" in txt
    assert (res["gates"]["V0"]["missing_worlds"][0][1] == 3009)


def test_e2e_series_selfcheck_failure_invalidates_the_series_analyses(tmp_path):
    make_fake_output(tmp_path)
    f = sorted((tmp_path / "worlds").glob("*_s3010.series.npz"))[0]
    z = dict(np.load(f)); k = [k for k in z if k.endswith(":x")][0]
    x = z[k].copy(); x[5, 0] *= 1.05; z[k] = x                                                           # alter one stored position NIS
    np.savez(f, **z); refresh_done(tmp_path, f.name[:-len(".series.npz")])                                # (a consistent .done: the file looks complete, only the series is inconsistent)
    res, txt = _analyse(tmp_path)
    assert not res["gates"]["V2"]["ok"] and res["gates"]["V2"]["n_fail"] >= 1
    assert res["hyp"]["H4"]["verdict"].startswith("NOT AVAILABLE") and res["hyp"]["H6"]["verdict"].startswith("INVALID") and not res["mech"]["available"] and not res["forks"]["available"]
    assert "INVALID" in txt and res["hyp"]["H1"]["verdict"] in ("REPRODUCED", "NOT REPRODUCED")                      # the series-free analyses still run


def test_e2e_v3_baseline_failure_makes_everything_invalid(tmp_path):
    make_fake_output(tmp_path)
    for f in (tmp_path / "worlds").glob("*_s30[01][0-9].jsonl"):
        lines = [json.loads(l) for l in open(f)]
        for r in lines:
            if r["label"] == "base":
                r["cov"] = {k: 0.3 for k in r["cov"]}                                                   # baseline coverage collapses
        open(f, "w").write("\n".join(json.dumps(r) for r in lines) + "\n"); refresh_done(tmp_path, f.name[:-len(".jsonl")])
    res, txt = _analyse(tmp_path)
    assert res["verdict_overall"].startswith("INVALID") and not res["gates"]["V3"]["ok"] and "hyp" not in res


def test_e2e_is_deterministic_and_reflects_registered_seed_streams(tmp_path):
    make_fake_output(tmp_path / "a"); make_fake_output(tmp_path / "b")
    r1, t1 = _analyse(tmp_path / "a"); r2, t2 = _analyse(tmp_path / "b")
    r1.pop("elapsed_s"), r2.pop("elapsed_s")
    assert json.dumps(R.jsonable(r1), sort_keys=True) == json.dumps(R.jsonable(r2), sort_keys=True) and t1.replace(str(tmp_path / "a"), "") == t2.replace(str(tmp_path / "b"), "")


def test_e2e_world_without_done_or_with_changed_file_does_not_count(tmp_path):
    make_fake_output(tmp_path)
    W = tmp_path / "worlds"
    (W / "2020-05-14-US-MTV-1_s3009.done").unlink()                                                     # (a) no .done: the world does not exist (a .tmp / partial world is never read)
    f = W / "2020-05-14-US-MTV-2_s3010.jsonl"; f.write_text(f.read_text() + "\n")                        # (b) a file changed after the .done was written (size / sha256 mismatch)
    res, txt = _analyse(tmp_path)
    assert res["verdict_overall"] == "INCOMPLETE" and set(map(tuple, res["gates"]["V0"]["missing_worlds"])) >= {("2020-05-14-US-MTV-1", 3009), ("2020-05-14-US-MTV-2", 3010)}
    inc = res["load_meta"]["incomplete"]
    assert inc["2020-05-14-US-MTV-1_s3009"] == ["no .done"] and any("size" in x or "sha256" in x for x in inc["2020-05-14-US-MTV-2_s3010"])
    assert res["gates"]["V1"]["status"] == "FAIL" and "integrity" in res["gates"]["V1"]["detail"]


def test_e2e_failed_prepare_line_is_expanded_counted_as_present_and_left_out_of_the_analysis(tmp_path):
    d0 = FAKE_CFG["drives"][0]
    make_fake_output(tmp_path, failed=[(d0, 3003, "gap:4"), (d0, 3004, "base")])
    res, _ = _analyse(tmp_path)
    assert res["gates"]["V0"]["ok"]                                                                       # a failed label counts as present (design 6.1 V0)
    assert res["d"]["cal"]["gap:4"]["n_failed"] == 1                                                      # one world lost for gap:4 (reported)
    assert res["d"]["cal"]["gap:4"]["n_worlds"] == len(FAKE_CFG["drives"]) * 3 - 1 - 1                     # minus the failed world and minus the world whose baseline failed (A3)
    assert res["gates"]["V3"]["init_rate"] < 1.0                                                          # the failed baseline is not an accepted initialisation
    runs, _meta = A.load_r2(tmp_path, log=lambda *a: None)
    exp = {(r["label"], r["setting"]) for r in runs if r["drive"] == d0 and r["seed"] == 3003 and r["label"] == "gap:4"}
    assert exp == {(lb, st) for (lb, st) in R.expected_cells("fault") if lb == "gap:4"} and all(r["failed"] for r in runs if r["drive"] == d0 and r["seed"] == 3003 and r["label"] == "gap:4")


def test_e2e_v1_consistency_of_done_records_and_smoke_world_is_ignored(tmp_path):
    make_fake_output(tmp_path)
    res0, _ = _analyse(tmp_path)
    assert res0["gates"]["V1"]["status"] == "PASS" and "identical identity fields" in res0["gates"]["V1"]["detail"]
    W = tmp_path / "worlds"; stem = "2020-05-14-US-MTV-1_s3003"
    d = json.loads((W / f"{stem}.done").read_text()); d["manifest_sha"] = "other"; (W / f"{stem}.done").write_text(json.dumps(d))
    res1, _ = _analyse(tmp_path)
    assert res1["gates"]["V1"]["status"] == "FAIL" and "inconsistent" in res1["gates"]["V1"]["detail"]
    # a smoke-seed world (5001) in the directory is not part of any group and changes nothing
    make_fake_output(tmp_path / "s", cfg=dict(FAKE_CFG, fault=FAKE_CFG["fault"] + (5001,)))
    res2, _ = _analyse(tmp_path / "s")
    assert res2["gates"]["V0"]["ok"] and res2["hyp"]["H2"]["levels"]["delay:0.5"]["d"] == pytest.approx(res0["hyp"]["H2"]["levels"]["delay:0.5"]["d"])


def test_format_agrees_with_the_simulation_side_constants():
    """Cross-check with the simulation side's code (constants and plan only; no simulation is run and no output is read)."""
    try:
        from coast import r2 as S
    except Exception as e:                                                      # pragma: no cover
        pytest.skip(f"coast.r2 not importable: {e}")
    assert tuple(S.SERIES_COLS) == R.SERIES_COLS and tuple(S.FORK_COLS_R2)[-len(R.FORK_EXTRA_COLS):] == R.FORK_EXTRA_COLS and len(S.FORK_COLS_R2) == 41
    assert (S.FAULT_SEEDS, S.CALIB_SEEDS, S.VALID_SEEDS) == (R.FAULT_SEEDS, R.CAL_SEEDS, R.VAL_SEEDS) and S.PLAN_CELLS_FAULT == R.N_CELLS_FAULT_WORLD and S.PLAN_CELLS_BASELINE == R.N_CELLS_BASE_WORLD
    cells = {(f["label"], st) for f, sts in S.plan_r2() for st in sts}
    assert cells == R.expected_cells("fault") and len(cells) == 100
    assert {(f["label"], st) for f, sts in S.plan_baseline_r2() for st in sts} == R.expected_cells("base")
    assert S.RFIX_FAULTS and {f"{c}:{v:g}" for c, v in S.RFIX_FAULTS} == set(R.H2_LEVELS) and S.BIAS_ONSET_LATE == R.X1_T_ON


@needs_run1
def test_run1_fork_files_base_error_and_delay_pairing_by_absolute_time():
    """Review calc 6 / 7: the run-1 fork files.  Baseline err1^2 over the 102 worlds: world mean 12.6 m^2, median 2.05 m^2; delay levels: matching by the relative `t` finds 0 of 1,637 forks, matching by the
    absolute time (here t + delay) finds all 1,637; Q x0.3 has negative Delta err^2 at long outages (the coverage damage is the too-small covariance, not a larger error)."""
    cache = {}
    def forks(c):
        f = c["fork_file"]
        if f not in cache:
            cache.clear(); cache[f] = np.load(RUN1_DIR / f)
        z = cache[f]; return [str(x) for x in z["cols"]], np.asarray(z[c["fork_key"]], float)
    want = {"base", "delay:0.5", "qscale:0.3"}; recs = {}
    with open(RUN1_DIR / "results_formal.jsonl") as fh:
        for l in fh:
            c = json.loads(l)
            if not c.get("failed") and c["setting"] == "cal" and c["label"] in want:
                recs[(c["drive"], c["seed"], c["label"])] = c
    e1 = []; n_t, n_abs, n_tot = 0, 0, 0; dq = {T: [] for T in (10, 30, 60)}
    for (d, s, lb), c in sorted(recs.items()):
        cols, a = forks(c); ix = {x: i for i, x in enumerate(cols)}
        if lb == "base":
            e1.append(np.mean(a[:, ix["err1"]] ** 2))
        elif lb == "delay:0.5":
            _, ab = forks(recs[(d, s, "base")])
            n_tot += len(a)
            cols2 = cols + ["t_abs"]
            n_t += len(R.fork_pairs(np.c_[a, a[:, 0]], np.c_[ab, ab[:, 0]], cols2)[0])                              # t_abs := t (no shift): fork times differ by the delay
            n_abs += len(R.fork_pairs(np.c_[a, a[:, 0] + 0.5], np.c_[ab, ab[:, 0]], cols2)[0])                      # t_abs := t + delay: the absolute times coincide
        else:
            _, ab = forks(recs[(d, s, "base")]); g = R.fork_growth_world(np.c_[a, a[:, 0]], np.c_[ab, ab[:, 0]], cols + ["t_abs"])
            for T in dq:
                dq[T].append(g["d_err2"][T])
    assert np.mean(e1) == pytest.approx(12.6, abs=0.05) and np.median(e1) == pytest.approx(2.05, abs=0.01) and len(e1) == 102
    assert (n_t, n_abs, n_tot) == (0, 1637, 1637)
    assert all(np.nanmean(dq[T]) < 0 for T in dq)


def test_e2e_damaged_series_cannot_move_the_series_free_verdicts(tmp_path):
    """Review 1: run-mean position NIS comes from stats_win; V2 fails for the damaged series but H1, H2, H3 and P1-P3 are bit-identical to the undamaged data."""
    make_fake_output(tmp_path / "a"); make_fake_output(tmp_path / "b")
    f = sorted((tmp_path / "b" / "worlds").glob("*_s3010.series.npz"))[0]
    z = dict(np.load(f)); k = [k for k in z if k.endswith(":x") and k.startswith("base@cal")][0]
    x = z[k].copy(); x[:, 0] *= 3.0; z[k] = x                                                           # a calibration baseline's whole position-NIS column x3
    np.savez(f, **z); refresh_done(tmp_path / "b", f.name[:-len(".series.npz")])
    ra, _ = _analyse(tmp_path / "a"); rb, _ = _analyse(tmp_path / "b")
    assert ra["gates"]["V2"]["ok"] and not rb["gates"]["V2"]["ok"]
    for h in ("H1", "H2", "H3"):
        assert json.dumps(R.jsonable(ra["hyp"][h]), sort_keys=True) == json.dumps(R.jsonable(rb["hyp"][h]), sort_keys=True), h
    for p in ("P1", "P2", "P3", "P5", "P8"):
        assert ra["P"][p] == rb["P"][p], p
    assert json.dumps(R.jsonable(ra["d"]), sort_keys=True) == json.dumps(R.jsonable(rb["d"]), sort_keys=True)
    assert rb["hyp"]["H4"]["verdict"].startswith("NOT AVAILABLE")                                      # only the series-based analyses are lost


def test_e2e_speed_nis_damage_is_caught_by_v2_and_missing_series_fails_v2(tmp_path):
    make_fake_output(tmp_path / "a")
    f = sorted((tmp_path / "a" / "worlds").glob("*_s3011.series.npz"))[0]
    z = dict(np.load(f)); k = [k for k in z if k.endswith(":x")][0]
    x = z[k].copy(); x[:, 1] *= 1.5; z[k] = x                                                           # speed NIS column altered (position NIS untouched)
    np.savez(f, **z); refresh_done(tmp_path / "a", f.name[:-len(".series.npz")])
    r, _ = _analyse(tmp_path / "a")
    assert not r["gates"]["V2"]["ok"] and r["gates"]["V2"]["max_rel_nisvel"] > 0.1
    make_fake_output(tmp_path / "b")
    g = sorted((tmp_path / "b" / "worlds").glob("*_s3003.series.npz"))[0]
    z = {k: v for k, v in dict(np.load(g)).items() if not k.startswith("gap:4@cal")}
    np.savez(g, **z); refresh_done(tmp_path / "b", g.name[:-len(".series.npz")])
    r2, _ = _analyse(tmp_path / "b")
    assert not r2["gates"]["V2"]["ok"] and r2["gates"]["V2"]["n_missing_series"] >= 1                      # a successful cal cell without a series is a V2 failure, not a silent drop


def test_e2e_v1_fail_makes_everything_invalid_and_gives_no_verdict(tmp_path):
    make_fake_output(tmp_path)
    W = tmp_path / "worlds"; stem = "2020-05-14-US-MTV-1_s3003"
    d = json.loads((W / f"{stem}.done").read_text()); d["manifest_sha"] = "other"; (W / f"{stem}.done").write_text(json.dumps(d))
    res, txt = _analyse(tmp_path)
    assert res["gates"]["V1"]["status"] == "FAIL" and res["verdict_overall"].startswith("INVALID (V1") and "hyp" not in res and "P" not in res
    assert "No hypothesis is evaluated: INVALID (V1" in txt and "HEADLINE" not in txt


def test_e2e_table_tr_base_column_and_report_contains_the_four_prescribed_contents(fake_nominal):
    d, res, txt = fake_nominal
    e = res["d"]["rstar"]["biasdrift:16"]
    assert e["base_nis_mean"] == pytest.approx(2.0, abs=0.2) and e["base_mean_cal"] < 0                        # R* column prints the baseline NIS; the L statistic (log R*/R) is kept apart
    assert "base NIS 1.9" in txt or "base NIS 2.0" in txt or "base NIS 1.8" in txt
    assert "SD of L" in txt and f"base NIS {A.fmt(res['d']['cal']['biasdrift:16']['base_nis_mean'], 2)} (" in txt            # cal column: baseline NIS mean (SD)
    # (1) detector b along-track and NIS-speed correlation versions
    assert all(k in res["det"] for k in ("b_along", "b_corr")) and "b along-track mean" in txt and "b NIS-speed correlation" in txt and ("b_along|init" in res["v4"])
    # (2) T-R: a and b for the cons, R* and rfix columns
    assert res["det_set"]["cons"]["delay:0.5"]["a"] is not None and res["det_set"]["rfix"]["biasdrift:16"]["b"] is not None and "a -, b -" not in txt.split("### Table T-R")[1].split("run 1 (baseline-only")[0].split("\n")[3]
    # (2b) every setting column reports V4 verdict and false-alarm rate next to a and b (design 3.7, 13 #15)
    tr = txt.split("### Table T-R")[1].split("run 1 (baseline-only")[0]
    assert tr.count("(V4 ") >= 20 and "(V4 pass, fa " in tr or "(V4 FAIL, fa " in tr
    for st in ("cal", "cons", "rstar", "rfix"):
        d_ = res["det_set"].get(st, {}).get("delay:0.5") if st != "cal" else None
        if d_:
            assert {"v4_a", "v4_b", "fa_a", "fa_b"} <= set(d_) and f"a {A.fmt(d_['a'], 2)} (V4 {'pass' if d_['v4_a'] else 'FAIL'}, fa {A.fmt(d_['fa_a'], 3)})" in tr
    row_cons = [l for l in tr.splitlines() if l.startswith("| delay:0.5 |")][0].split("|")[3]
    assert "V4" in row_cons and "fa " in row_cons
    # (3) biasdrift_late monitoring-segment versions
    assert set(res["late_monitoring"]["biasdrift_late:16"]) >= {"a", "du"} and "Monitoring-segment versions" in txt
    # (4) H4 combined false-alarm sentence and the measured value
    assert "combined false-alarm rate (either exceeds its threshold) can reach about 10 %" in txt and res["h4_fa"]["init"]["n"] > 0
    # fork variant with only in_eff forks, H7 intervals, bootstrap invalid counts, V2 rho note
    assert "in_eff = 1" in txt and "in_eff" in res["forks"]["level"]["biasdrift:16"] and "Bootstrap replicates without a defined d" in txt and "rho checked in" in txt and "cells without rho" in txt


def test_e2e_registered_flag_needs_the_registered_bootstrap_size_and_missing_run1_is_announced(tmp_path):
    make_fake_output(tmp_path)
    res, txt = A.analyse_dir(tmp_path, nboot=100, test_cfg=TEST_CFG, run1_dir=str(tmp_path / "no_such_run1"), log=lambda *a, **k: None)
    assert res["registered"] is False and res["run1_missing"] and "run 1 columns are missing" in txt


def test_p4_not_available_when_f2_is_not_estimable_end_to_end():
    """F2 needs an absorbed and a visible class among the H1-rejected classes; with none rejected it is NaN -> NOT AVAILABLE (was: REPRODUCED)."""
    f2, _ = A.f2_for_classes(dict(by_drive={"lever:16": {"d1": 0.1, "d2": 0.2}, "biasdrift:16": {"d1": 0.0, "d2": 0.1}}), [], nboot=50, seed=0)
    assert np.isnan(f2["registered"]["diff"]) and R.p4_verdict(f2["registered"])["verdict"].startswith("NOT AVAILABLE")


def test_e2e_rho_missing_or_wrong_fails_v2_and_v2_failure_invalidates_exactly_the_series_derived_verdicts(tmp_path):
    """Design 5.8 items 2 and 5: V2 failure -> sections 4.3, 4.4, speed-NIS d / d-u, 4.6, 5 and H4, H5, H6, P7 are INVALID; H1-H3, H8, H9, P1-P6, P8, P9 and detectors a, b are unaffected."""
    make_fake_output(tmp_path / "a"); make_fake_output(tmp_path / "b")
    W = tmp_path / "b" / "worlds"; stem = "2020-05-14-US-MTV-1_s3003"
    lines = [json.loads(l) for l in open(W / f"{stem}.jsonl")]
    for r in lines:
        if r["label"] == "gap:4" and r["setting"] == "cal":
            r["rho"] = {"init": r["rho"]["init"] + 0.01, "bias": r["rho"]["bias"]}                       # a wrong stored rho
    open(W / f"{stem}.jsonl", "w").write("\n".join(json.dumps(r) for r in lines) + "\n"); refresh_done(tmp_path / "b", stem)
    ra, _ = _analyse(tmp_path / "a"); rb, txtb = _analyse(tmp_path / "b")
    assert ra["gates"]["V2"]["ok"] and not rb["gates"]["V2"]["ok"] and rb["gates"]["V2"]["max_rel_rho"] > 1e-3
    for h in ("H4", "H5", "H6"):
        assert rb["hyp"][h]["verdict"].startswith(("INVALID", "NOT AVAILABLE")), h
    assert rb["P"]["P7"]["verdict"].startswith("INVALID") and "d" not in rb["det"] and "du" not in rb["det"] and "j_en" not in rb["det"] and not rb["mech"]["available"] and not rb["x1"]["available"] if "x1" in rb else True
    assert not rb.get("seq") and "a" in rb["det"] and "b" in rb["det"]
    for h in ("H1", "H2", "H3", "H8", "H9"):
        assert json.dumps(R.jsonable(ra["hyp"][h]), sort_keys=True) == json.dumps(R.jsonable(rb["hyp"][h]), sort_keys=True), h
    for p in ("P1", "P2", "P3", "P4", "P5", "P6", "P8", "P9"):
        assert ra["P"][p] == rb["P"][p], p
    # a missing rho field
    make_fake_output(tmp_path / "c"); W = tmp_path / "c" / "worlds"
    lines = [json.loads(l) for l in open(W / f"{stem}.jsonl")]; [r.pop("rho", None) for r in lines if r["label"] == "base" and r["setting"] == "cal"]
    open(W / f"{stem}.jsonl", "w").write("\n".join(json.dumps(r) for r in lines) + "\n"); refresh_done(tmp_path / "c", stem)
    rc, _ = _analyse(tmp_path / "c"); assert not rc["gates"]["V2"]["ok"] and rc["gates"]["V2"]["n_rho_missing"] == 1


@pytest.mark.parametrize("field", ["manifest_sha", "tend", "pool_digest", "rtable_sha256", "toff_sha256", "python", "numpy", "scipy"])
def test_e2e_v1_compares_each_identity_field_of_the_done_records(tmp_path, field):
    make_fake_output(tmp_path)
    W = tmp_path / "worlds"; stem = "2020-05-14-US-MTV-1_s3003"
    d = json.loads((W / f"{stem}.done").read_text()); d[field] = "other" if field != "tend" else 999.0; (W / f"{stem}.done").write_text(json.dumps(d))
    res, _ = _analyse(tmp_path)
    assert res["gates"]["V1"]["status"] == "FAIL" and field in res["gates"]["V1"]["detail"] and res["verdict_overall"].startswith("INVALID (V1") and "hyp" not in res


def test_v1_empty_manifest_is_not_checked_and_lock_config_error_files_are_ignored(tmp_path):
    make_fake_output(tmp_path, manifest_sha="")
    assert (tmp_path / "lock_0_10").exists() and (tmp_path / "run_config_formal.json").exists() and (tmp_path / "errors").is_dir()
    res, _ = _analyse(tmp_path)
    assert res["gates"]["V1"]["status"] == "NOT_CHECKED" and res["verdict_overall"] == "ANALYSED" and res["load_meta"]["error_files"] == []
    (tmp_path / "errors" / "2020-05-14-US-MTV-1_s3003.txt").write_text("trace")                  # errors/ listed (the world currently fails), nothing else changes
    assert _analyse(tmp_path)[0]["load_meta"]["error_files"] == ["2020-05-14-US-MTV-1_s3003.txt"]


SMOKE = ROOT / "runs/r2_smoke"


@pytest.mark.skipif(not (SMOKE / "worlds").exists(), reason="no simulation-side smoke output")
def test_smoke_output_format_only_no_statistics():
    """Format check against the simulation side's smoke output: keys, dtype, shape, rho and .done fields; the loader's READERS are used, no statistic is computed."""
    for st in A.world_stems(SMOKE):
        done = A.world_done(SMOKE, st)
        assert A.world_problems(SMOKE, st, done, True) == [] and all(k in done for k in A.ID_FIELDS)
        recs = [json.loads(l) for l in open(SMOKE / "worlds" / f"{st}.jsonl")]
        zs, zf = np.load(SMOKE / "worlds" / f"{st}.series.npz"), np.load(SMOKE / "worlds" / f"{st}.forks.npz")
        assert [str(c) for c in zs["cols"]] == list(R.SERIES_COLS) and len([str(c) for c in zf["cols"]]) == 41
        for r in recs:
            if r.get("failed"):
                continue
            assert all(k in r for k in ("t_stat0", "t_eff0", "t_tr0", "n_epoch", "series_key", "rho", "stats_win", "cov", "rv", "donor", "init"))
            assert set(r["rho"]) == {"init", "bias"}
            ser = A.read_series(zs, r["series_key"])
            assert ser["t"].dtype == np.float64 and ser["ci"].dtype == np.int32 and ser["status"].dtype == np.int8 and ser["nis_pos"].dtype == np.float32 and len(ser["t"]) == r["n_epoch"]
            if r.get("fork_key"):
                a = zf[r["fork_key"]]; assert a.dtype == np.float64 and a.ndim == 2 and a.shape[1] == 41


def _sim_pool():
    rng = np.random.default_rng(0)
    return {"2020-01-01": [rng.standard_normal((400, 2)) * 1.3], "2020-01-02": [rng.standard_normal((300, 2)) * 2.0, rng.standard_normal((300, 2))]}


def _sim_truth(t_end=420.0):
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path(t_end=t_end, stops=())
    return truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))


def test_cross_end_simulation_output_passes_the_analysis_v2_with_the_real_r_table():
    """Cross-end test (review N1): the simulation side's own run (real R table, seed 5001 outside the registered sets, one synthetic trajectory, base@cal only) is handed to the analysis V2
    self-consistency check, which must pass.  Only PASS / FAIL is asserted; no statistic of the run is printed.  Catches constants or definitions that differ between the two ends
    (the hard-coded 3.381 of the first version failed here: rho off by 2.8e-3 against a limit of 1e-5)."""
    rt = ROOT / R.R_TABLE_PATH
    if not rt.exists():
        pytest.skip("R table not present")
    try:
        from coast import c2, r2 as S
    except Exception as e:                                                       # pragma: no cover
        pytest.skip(f"coast.r2 not importable: {e}")
    rcal = c2.load_R(str(rt))
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    out = S.run_world_r2("2020-01-01-US-X-1", "Pixel4", 5001, [(c2.fault(), ["cal"])], pool=_sim_pool(), rcal=rcal, truth=_sim_truth(), mount="portrait", mode="new", **kw)
    rec = out["cells"][0]; sr = out["series"]["base@cal"]
    assert not rec.get("failed") and sr["x"].shape[1] == len(R.SERIES_COLS)
    ser = {"t": sr["t"], "ci": sr["ci"], "status": sr["s"], **{c: sr["x"][:, j] for j, c in enumerate(R.SERIES_COLS)}}
    true_tr = float(rec["rv"] * (rcal["pos"][0] + rcal["pos"][1]))                                        # the value the simulation uses (R table, rv multiplied in)
    hdr = dict(t_stat0=rec["t_stat0"], t_eff0=rec["t_eff0"], t0=rec["t_tr0"], rho=rec["rho"], trRp_EN=rec.get("trRp_EN", true_tr))
    v2 = R.selfcheck_series(ser, hdr, rec["stats_win"], rec["rv"])
    assert v2["ok"], "analysis V2 rejects the simulation's own output"
    # the hard-coded constant of the first version does NOT reproduce the stored rho (the test has power)
    assert R.selfcheck_series(ser, dict(hdr, trRp_EN=3.381 * rec["rv"]), rec["stats_win"], rec["rv"])["rel_rho"] > 1e-4
    if "trRp_EN" not in rec:
        pytest.skip("the simulation side does not write trRp_EN yet (the check above used the R-table value)")
    assert abs(rec["trRp_EN"] / rec["rv"] - R.TR_RP_EN_CAL) / R.TR_RP_EN_CAL < R.TR_RP_EN_TOL


def test_cross_end_constants_agree():
    """Every constant the analysis keeps that the simulation also uses (review N1 item 3)."""
    try:
        from coast import c2, r2 as S
    except Exception as e:                                                       # pragma: no cover
        pytest.skip(f"coast.r2 not importable: {e}")
    rt = ROOT / R.R_TABLE_PATH
    assert S.BIAS_ONSET_LATE == R.X1_T_ON and c2.BIAS_RAMP == R.X1_RAMP and R.X1_T_ON + R.X1_RAMP == 860.0
    assert S.R_SETTINGS_R2["rfix"] == R.RFIX_RV and S.R_SETTINGS_R2["cal"] == 1.0 and S.R_SETTINGS_R2["cons"] == 4.0
    assert tuple(c2.KEEP_T) == tuple(R.KEEP_T) and c2.FAULT_GRID is R.FAULT_GRID or c2.FAULT_GRID == R.FAULT_GRID
    assert S.TINY_DELAY == 0.001 and tuple(S.LATE_K) == (6, 16) and S.LATE_CLS == "biasdrift_late" and tuple(S.Q_LOW_LEVELS) == (0.1, 0.3)
    assert abs(float(c2.chi2.ppf(1 - 1e-4, 2)) - c2.GATE_NIS) < 1e-12 and c2.MAXREJ == 5                  # gate constants: the analysis never uses a hard-coded gate or 5.991
    if rt.exists():
        rc = c2.load_R(str(rt))
        assert float(rc["pos"][0] + rc["pos"][1]) == pytest.approx(R.TR_RP_EN_CAL, rel=R.TR_RP_EN_TOL) and rc["pos"][2] == c2.SIG_PZ ** 2 == 64.0
        assert R.rcal_values()["vel"].tolist() == rc["vel"].tolist() and R.rcal_values()["pos"].tolist() == rc["pos"].tolist()       # J weights: one source
    toff = ROOT / "runs/c2_supp_20261030/toff.json"
    if toff.exists():
        assert tuple(sorted(json.load(open(toff)))) == tuple(R.DRIVES)
    try:
        import r2_run as RR
        assert RR.T_ABS_TOL == R.T_ABS_TOL and RR.DEFAULT_TEND == 1500.0 and tuple(RR.r2.FAULT_SEEDS) == R.FAULT_SEEDS
    except ImportError:                                                           # pragma: no cover
        pass


def test_missing_or_inconsistent_trrp_is_a_v2_failure_or_an_error(tmp_path):
    make_fake_output(tmp_path / "a")
    W = tmp_path / "a" / "worlds"; stem = "2020-05-14-US-MTV-1_s3003"
    lines = [json.loads(l) for l in open(W / f"{stem}.jsonl")]
    for r in lines:
        if r["label"] == "base" and r["setting"] == "cal":
            r.pop("trRp_EN")
    open(W / f"{stem}.jsonl", "w").write("\n".join(json.dumps(r) for r in lines) + "\n"); refresh_done(tmp_path / "a", stem)
    res, _ = _analyse(tmp_path / "a")
    assert not res["gates"]["V2"]["ok"] and res["hyp"]["H4"]["verdict"].startswith("NOT AVAILABLE") and res["hyp"]["H2"]["levels"]        # series-free verdicts still produced
    make_fake_output(tmp_path / "b"); W = tmp_path / "b" / "worlds"
    lines = [json.loads(l) for l in open(W / f"{stem}.jsonl")]
    for r in lines:
        if r["label"] == "base" and r["setting"] == "cal":
            r["trRp_EN"] = 3.381 * r["rv"]                                                                # the old hard-coded constant: refused by the loader
    open(W / f"{stem}.jsonl", "w").write("\n".join(json.dumps(r) for r in lines) + "\n"); refresh_done(tmp_path / "b", stem)
    with pytest.raises(A.SchemaError, match="trRp_EN"):
        A.load_r2(tmp_path / "b", log=lambda *a, **k: None)


def test_x1_verdict_treats_nan_power_as_not_judged_and_v1_missing_identity_field_fails(tmp_path):
    assert R.x1_verdict(True, True, np.nan, 0.5) .startswith("SEQUENTIAL") and R.x1_verdict(True, True, np.nan, 0.1) == "INCONCLUSIVE" and R.x1_verdict(True, True, np.nan, np.nan) == "INCONCLUSIVE"
    assert R.x1_verdict(True, True, 0.1, 0.2).startswith("NOT DETECTED")
    make_fake_output(tmp_path)
    W = tmp_path / "worlds"
    for f in W.glob("*.done"):                                                  # an identity field absent from EVERY .done must not read as 'consistent'
        d = json.loads(f.read_text()); d.pop("pool_digest"); f.write_text(json.dumps(d))
    res, _ = _analyse(tmp_path)
    assert res["gates"]["V1"]["status"] == "FAIL" and "pool_digest" in res["gates"]["V1"]["detail"] and res["verdict_overall"].startswith("INVALID (V1")


def test_v2_failure_banner_lists_every_series_derived_analysis(tmp_path):
    make_fake_output(tmp_path)
    f = sorted((tmp_path / "worlds").glob("*_s3010.series.npz"))[0]
    z = dict(np.load(f)); k = [k for k in z if k.endswith(":x")][0]; x = z[k].copy(); x[5, 1] *= 1.2; z[k] = x
    np.savez(f, **z); refresh_done(tmp_path, f.name[:-len(".series.npz")])
    _, txt = _analyse(tmp_path)
    assert all(w in txt for w in ("X1", "d and d-u", "X2 / J", "H4, H5, H6, H7 and P7", "unaffected"))
