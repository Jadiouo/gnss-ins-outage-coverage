"""C2 fault-injection simulator and analysis: no raw dataset needed (synthetic path from conftest)."""
import numpy as np
import pytest

from coast import c2, c2_analysis as an, initialize

RCAL = dict(pos=np.array([1.64, 1.74, 64.0]), vel=np.array([0.0115, 0.0121]))


def _pool():
    rng = np.random.default_rng(0)
    return {"2020-01-01": [rng.standard_normal((400, 2)) * 1.3], "2020-01-02": [rng.standard_normal((300, 2)) * 2.0, rng.standard_normal((300, 2))]}


def test_block_bootstrap_shape_and_determinism():
    s = _pool()["2020-01-01"]
    a = c2.block_bootstrap(np.random.default_rng(1), 250, s); b = c2.block_bootstrap(np.random.default_rng(1), 250, s)
    assert a.shape == (250, 2) and np.array_equal(a, b)
    # every output block is a contiguous slice of the source series
    blk = a[:30]
    assert any(np.array_equal(blk, s[0][j:j + 30]) for j in range(len(s[0]) - 30))


def test_vel_noise_unit_scale():
    v = c2.vel_noise(np.random.default_rng(0), 40000, np.array([0.1, 0.1]))
    assert 0.08 < v.std() < 0.12 and v.shape == (40000, 2)
    r1 = np.corrcoef(v[:-1, 0], v[1:, 0])[0, 1]
    assert abs(r1 - np.exp(-1 / c2.VEL_TAU)) < 0.05


def test_donor_date_excludes_own_date(truth):
    w = c2.make_world("2020-01-01-US-X-1", "Pixel4", 0, pool=_pool(), rcal=RCAL, truth=truth)
    assert w.donor == "2020-01-02"


def test_tune_rstar_converges_on_monotone_nis():
    f = lambda rv: 2.0 * 0.5 / rv ** 0.7 * 1.0      # NIS = 1 at rv = 1 ; wants NIS = 2  -> rv = 0.5**(1/0.7)
    rv, m, conv, n = c2.tune_rstar(f)
    assert conv and abs(m / 2 - 1) < 0.03 and abs(rv - 0.5 ** (1 / 0.7)) < 0.03 and n <= 4
    assert c2.tune_rstar(lambda rv: float("nan"))[2] is False


def test_fault_grid_frozen():
    # the pre-registered grid (C2_DESIGN s4 + s12: lever/offset 8,16 added, biasdrift re-anchored to Q multiples) -- changing it needs a design amendment
    assert {k: v[1] for k, v in c2.FAULT_GRID.items()} == {
        "delay": (0.1, 0.2, 0.3, 0.5), "lever": (0.5, 1.0, 2.0, 4.0, 8.0, 16.0), "offset": (0.5, 1.0, 2.0, 4.0, 8.0, 16.0), "colorR": (5.0, 15.0, 45.0, 120.0),
        "qscale": (0.1, 0.3, 3.0, 10.0), "rscale": (0.5, 1.5, 2.5, 4.0), "biasdrift": (1, 3, 6, 16), "gap": (0.5, 1.0, 2.0, 4.0),
        "transpose": (1,), "yaw90": (1,)}
    assert {k: v[0] for k, v in c2.FAULT_GRID.items()}["delay"] == "absorbed"
    assert c2.R_SETTINGS == {"cal": 1.0, "cons": 4.0}
    assert all(set(c2.PILOT_VALS[k]) <= set(v[1]) for k, v in c2.FAULT_GRID.items())


@pytest.fixture(scope="module")
def world(request):
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path(t_end=420.0, stops=())
    tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    return c2.make_world("2020-01-01-US-X-1", "Pixel4", 3, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait")


def test_faults_are_paired_and_specific(world):
    w = world
    P0, V0 = c2.impose_gnss(w, c2.fault()); A0, G0 = c2.impose_imu(w, c2.fault())
    assert np.array_equal(A0, w.A0)
    # offset: shifts positions by exactly the offset, leaves velocity and IMU untouched
    P1, V1 = c2.impose_gnss(w, c2.fault("offset", 2.0)); A1, _ = c2.impose_imu(w, c2.fault("offset", 2.0))
    assert np.allclose(P1[:, :2] - P0[:, :2], 2.0 * np.array(c2.OFFSET_DIR)) and np.array_equal(V1, V0) and np.array_equal(A1, A0)
    # Q scale: no data change at all (filter-side fault)
    P2, V2 = c2.impose_gnss(w, c2.fault("qscale", 10.0))
    assert np.array_equal(P2, P0) and np.array_equal(V2, V0)
    # lever: horizontal shift magnitude = |lever|, rotates with heading
    P3, _ = c2.impose_gnss(w, c2.fault("lever", 2.0))
    assert np.allclose(np.hypot(*(P3[:, :2] - P0[:, :2]).T), 2.0)
    # R scale: noise (not the signal) is multiplied
    P4, V4 = c2.impose_gnss(w, c2.fault("rscale", 3.0))
    assert np.allclose(P4[:, :2] - w.pc[:, :2], 3.0 * w.boot)
    # colored R preserves the noise variance (approximately) but raises the lag-1 autocorrelation
    P5, _ = c2.impose_gnss(w, c2.fault("colorR", 120.0)); n5 = P5[:, :2] - w.pc[:, :2]
    assert 0.5 < n5.std() / w.boot.std() < 1.5
    # delay: time stamps shift by d, values unchanged
    A6, G6 = c2.impose_imu(w, c2.fault("delay", 0.3))
    assert np.allclose(A6[:, 0] - w.A0[:, 0], 300.0) and np.array_equal(A6[:, 1:], w.A0[:, 1:])


def test_gap_removes_samples_in_both_streams(world):
    A, G = c2.impose_imu(world, c2.fault("gap", 4.0))
    assert len(A) < len(world.A0) and len(G) < len(world.G0)
    assert np.array_equal(A[:, 0], G[:, 0])                       # same stamps removed
    dt = np.diff(A[:, 0] / 1e3); assert dt.max() >= 3.9           # a 4 s hole exists
    t0 = world.tr["t0"]; assert A[A[:, 0] / 1e3 < t0 + c2.GAP_FIRST].shape[0] == (world.A0[:, 0] / 1e3 < t0 + c2.GAP_FIRST).sum()


def test_bias_drift_zero_before_onset(world):
    A, _ = c2.impose_imu(world, c2.fault("biasdrift", 16)); d = A[:, 1:] - world.A0[:, 1:]
    t = world.A0[:, 0] / 1e3 - world.tr["t0"]
    assert np.abs(d[t < c2.BIAS_ONSET]).max() == 0 and np.abs(d[t > c2.BIAS_ONSET + c2.BIAS_RAMP]).max() > 0.1


def test_transpose_patch_is_scoped(world):
    orig = initialize.gravity_align
    with c2.transposed_alignment(True):
        assert initialize.gravity_align is not orig
        fm = np.array([0.3, -0.2, 9.7]); assert np.allclose(initialize.gravity_align(fm), orig(fm).T)
    assert initialize.gravity_align is orig


def test_baseline_run_and_fault_effects(world):
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    base = c2.prepare(world, c2.fault()); assert base["ok"]
    rb = c2.run_filter(base, 1.0, **kw)
    assert rb["stats"]["n_upd"] > 50 and np.isfinite(rb["stats"]["nis_mean"]) and len(rb["forks"]) >= 3
    off = c2.prepare(world, c2.fault("offset", 4.0)); ro = c2.run_filter(off, 1.0, **kw)
    # same world + same init: only the measurement bias differs -> outage error at T=1 s is larger for the offset fault
    e_b = np.mean([f["rec"][1][0] for f in rb["forks"]]); e_o = np.mean([f["rec"][1][0] for f in ro["forks"]])
    assert e_o > e_b + 1.5
    # R scale of the filter changes the NIS mean in the expected direction
    r2 = c2.run_filter(base, 4.0, **kw); assert r2["stats"]["nis_mean"] < rb["stats"]["nis_mean"]
    # deterministic
    assert c2.run_filter(base, 1.0, **kw)["stats"] == rb["stats"]


def test_run_world_cells_and_rstar(world):
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    cells = c2.run_world("2020-01-01-US-X-1", "Pixel4", 3, [(c2.fault(), ["cal", "rstar"])], pool=_pool(), rcal=RCAL, truth=world.tr, mount="portrait", **kw)
    by = {c["setting"]: c for c in cells}
    assert by["cal"]["rv"] == 1.0 and by["rstar"]["rv"] != 1.0 and "rstar_conv" in by["rstar"]
    assert set(by["cal"]["cov"]) == set(c2.KEEP_T)


def _cells(rng, nd=17, ns=6, shift=0.0, label="base", setting="cal", nis_mu=0.9):
    out = []
    for d in range(nd):
        for s in range(ns):
            out.append(dict(drive=f"d{d}", seed=s, label=label, setting=setting, rv=1.0, cov={30: 0.9 - shift + rng.normal(0, 0.03), 10: 0.8}, nfork=15,
                            stats=dict(nis_mean=nis_mu + rng.normal(0, 0.05) + shift, along_mean=rng.normal(0, 0.05), corr_nis_speed=rng.normal(0.1, 0.05))))
    return out


def test_threshold_false_alarm_and_power():
    rng = np.random.default_rng(0)
    base = _cells(rng, ns=40); thr = an.calibrate(base, "cal")
    for d in an.DETECTORS:
        for mode in an.MODES:
            fa = np.mean([an.reject(an.stat(c, d), thr[d], mode) for c in base])
            assert abs(fa - 0.05) < 0.012, (d, mode, fa)
    shifted = _cells(rng, ns=6, shift=0.4, label="x")
    p, lo, hi, n = an.power(shifted, thr, "x", "cal", "nis", "two")
    assert p > 0.95 and n == 17 and lo <= p <= hi
    same = _cells(rng, ns=6, label="y"); assert an.power(same, thr, "y", "cal", "nis", "two")[0] < 0.2


def test_paired_delta_and_break_test_and_holm():
    rng = np.random.default_rng(1)
    base = _cells(rng, ns=2); flt = _cells(rng, ns=2, shift=0.2, label="f")
    for b, f in zip(base, flt):                       # make pairs share noise: f = b - 0.2
        f["cov"] = {30: b["cov"][30] - 0.2, 10: 0.7}
    dm, ds = an.by_drive_mean(an.paired_delta(base + flt, "f", "cal", 30))
    assert len(ds) == 17 and np.allclose(dm, -0.2)
    m, se, t, p = an.break_test(dm + rng.normal(0, 0.01, len(dm)))
    assert p < 1e-6 and m < -0.19
    m0, _, _, p0 = an.break_test(np.full(17, -0.05) + rng.normal(0, 0.01, 17)); assert p0 > 0.99
    adj, rej = an.holm([0.001, 0.02, 0.2, 0.04]); assert list(rej) == [True, False, False, False] and adj[0] == pytest.approx(0.004)


def test_variance_components():
    rng = np.random.default_rng(2)
    by = {i: list(rng.normal(0, 0.05) + rng.normal(0, 0.02, 4)) for i in range(60)}
    sb, sw, k, n = an.variance_components(by)
    assert abs(np.sqrt(sb) - 0.05) < 0.012 and abs(np.sqrt(sw) - 0.02) < 0.004 and k == 60 and n == 4


def test_noise_pool_bundle_matches_per_file(tmp_path):
    rng = np.random.default_rng(0); e = {"2020-05-21-US-MTV-1__Pixel4": rng.standard_normal((50, 2)), "2020-05-21-US-MTV-2__Pixel4": rng.standard_normal((60, 2)),
                                          "2020-06-04-US-MTV-1__Pixel4XL": rng.standard_normal((70, 2))}
    d1 = tmp_path / "files"; d2 = tmp_path / "bundle"; d1.mkdir(); d2.mkdir()
    for k, v in e.items():
        np.savez(d1 / f"resid_dev__{k}.npz", e_span=v, t=np.arange(len(v)))
    np.savez(d2 / "resid_dev_espan.npz", **e)
    a, b = c2.load_noise_pool(str(d1)), c2.load_noise_pool(str(d2))
    assert sorted(a) == sorted(b) == ["2020-05-21", "2020-06-04"] and [len(x) for x in a["2020-05-21"]] == [len(x) for x in b["2020-05-21"]] == [50, 60]


def test_choose_offset_returns_first_accepted(monkeypatch):
    calls = []

    def fake_make(drv, ph, seed, **kw):
        calls.append(kw["t_off"]); w = c2.World(); w.tr = dict(t0=0.0, t1=1500.0); w.t_off = kw["t_off"]; return w

    monkeypatch.setattr(c2, "make_world", fake_make)
    monkeypatch.setattr(c2, "prepare", lambda w, f: dict(ok=True, init=dict(accepted=w.t_off >= 600)))
    assert c2.choose_offset("d", "p", pool={}, rcal=RCAL) == (600.0, True) and calls == [0.0, 300.0, 600.0]
    monkeypatch.setattr(c2, "prepare", lambda w, f: dict(ok=True, init=dict(accepted=False)))
    assert c2.choose_offset("d", "p", pool={}, rcal=RCAL) == (0.0, False)


def test_accepted_worlds_restrict():
    mk = lambda d, s, lab, acc: dict(drive=d, seed=s, label=lab, setting="cal", init=dict(accepted=acc))
    cells = [mk("a", 0, "base", True), mk("a", 0, "x:1", True), mk("b", 0, "base", False), mk("b", 0, "x:1", True)]
    assert an.accepted_worlds(cells) == {("a", 0)} and len(an.restrict(cells)) == 2


def test_balanced_donor_rule_covers_all_dates():
    pool = {f"2020-0{m}-01": [np.zeros((100, 2))] for m in range(1, 9)}
    drives = [f"2020-09-0{i}-US-X-1" for i in range(1, 9)]
    seen = {}
    for seed in range(8):
        for d in drives:
            w = c2.make_world(d, "Pixel4", seed, pool=pool, rcal=RCAL, truth=_flat_truth(), donor_rule="balanced")
            seen[w.donor] = seen.get(w.donor, 0) + 1
    assert len(seen) == 8 and max(seen.values()) <= 2 * min(seen.values())
    w1 = c2.make_world(drives[0], "Pixel4", 3, pool=pool, rcal=RCAL, truth=_flat_truth(), donor_rule="balanced")
    w2 = c2.make_world(drives[0], "Pixel4", 3, pool=pool, rcal=RCAL, truth=_flat_truth(), donor_rule="balanced"); assert w1.donor == w2.donor


def _flat_truth():
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path(t_end=120.0, stops=())
    return truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))


# ---------------------------------------------------------------------------------------------------- s12 revisions
def test_bias_amplitudes_are_q_multiples():
    """k = largest change within 60 s in units of the filter's Q-allowed random-walk sigma (qba*sqrt(60), qbg*sqrt(60))."""
    sa, sg = 2e-3 * np.sqrt(60), 2e-5 * np.sqrt(60)
    assert sa == pytest.approx(0.015492, rel=1e-3) and sg == pytest.approx(1.5492e-4, rel=1e-3)
    t = np.arange(0, 3600, 0.5)
    for k in (1, 3, 6, 16):
        aa, ag = c2.bias_amplitudes(k)
        xa = aa * np.sin(2 * np.pi * t / c2.BIAS_PERIOD_A + 0.7); xg = ag * np.sin(2 * np.pi * t / c2.BIAS_PERIOD_G + 0.3)
        da = np.max(np.abs(xa[120:] - xa[:-120])); dg = np.max(np.abs(xg[120:] - xg[:-120]))        # 120 samples = 60 s
        assert da == pytest.approx(k * sa, rel=0.02) and dg == pytest.approx(k * sg, rel=0.02)
    assert c2.bias_amplitudes(6)[0] == pytest.approx(6 * c2.bias_amplitudes(1)[0])


def test_parse_setting_and_windows():
    assert c2.parse_setting("cal") == ("cal", True) and c2.parse_setting("rstar_ng") == ("rstar", False) and c2.parse_setting("cal_ng") == ("cal", False)
    assert c2.eff_window("biasdrift") == "bias" and c2.eff_window("lever") == "init" and an.eff_window("biasdrift") == "bias"
    cell = dict(cls="biasdrift", setting="cal", rv=1.0, stats=dict(nis_mean=1, along_mean=0, corr_nis_speed=0),
                stats_win={"init": dict(nis_mean=1, along_mean=0, corr_nis_speed=0), "bias": dict(nis_mean=5, along_mean=0, corr_nis_speed=0)})
    assert an.stat(cell, "nis") == 5 and an.stat(cell, "nis", "init") == 1          # biasdrift is judged in the post-ramp window
    assert an.stat(dict(cell, cls="lever"), "nis") == 1


def test_formal_plan_counts():
    import importlib.util, pathlib
    sp = importlib.util.spec_from_file_location("c2_run", pathlib.Path(__file__).resolve().parents[1] / "scripts" / "c2_run.py")
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    plan = m.plan_formal(); labs = {f["label"]: st for f, st in plan}
    assert len(plan) == 1 + sum(len(v[1]) for v in c2.FAULT_GRID.values()) == 39
    assert labs["rscale:4"] == ["cal", "rstar", "cons", "cal_ng", "rstar_ng"] and labs["lever:16"] == ["cal", "rstar", "cons", "cal_ng", "rstar_ng"]
    assert labs["rscale:0.5"] == ["cal", "cal_ng"] and labs["delay:0.1"] == ["cal"] and labs["lever:8"] == ["cal", "rstar", "cal_ng", "rstar_ng"]
    assert {f["label"] for f, _ in m.make_plan("repilot")} == {"base", "biasdrift:1", "lever:16", "rscale:4", "yaw90:1"}


def test_gate_switch_changes_rejections(world):
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    p = c2.prepare(world, c2.fault("rscale", 6.0)); assert p["ok"]
    on = c2.run_filter(p, 1.0, gate=True, **kw); off = c2.run_filter(p, 1.0, gate=False, **kw)
    assert on["stats"]["n_rej"] > 0 and off["stats"]["n_rej"] == 0
    assert off["stats"]["n_upd"] > on["stats"]["n_upd"] and off["stats"]["nis_mean"] > on["stats"]["nis_mean"]      # the gate truncates the NIS tail
    cells = c2.run_world("2020-01-01-US-X-1", "Pixel4", 3, [(c2.fault("rscale", 6.0), ["cal", "cal_ng"])], pool=_pool(), rcal=RCAL, truth=world.tr, mount="portrait", **kw)
    by = {c["setting"]: c for c in cells}
    assert by["cal"]["gate"] is True and by["cal_ng"]["gate"] is False and by["cal_ng"]["stats"]["n_rej"] == 0 and by["cal"]["stats"]["n_rej"] > 0


def test_per_fork_records_saved_and_consistent(world, tmp_path):
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    cells = c2.run_world("2020-01-01-US-X-1", "Pixel4", 3, [(c2.fault("gap", 2.0), ["cal"]), (c2.fault(), ["cal"])], pool=_pool(), rcal=RCAL, truth=world.tr, mount="portrait", **kw)
    c = cells[0]; fa = c["fork_arr"]
    assert fa.shape == (c["nfork"], len(c2.FORK_COLS)) and c["nfork"] >= 3
    ix = {k: i for i, k in enumerate(c2.FORK_COLS)}
    for T in (1, 10, 30):
        v = fa[:, ix[f"cov{T}"]]; assert np.nanmean(v) == pytest.approx(c["cov"][T])
        assert np.array_equal(v == 1.0, fa[:, ix[f"nees{T}"]] <= c2.C95)
    assert np.nanmean(np.abs(fa[:, ix["yaw_err"]]) > 10) == pytest.approx(c["unhealed_rate"])
    assert np.all(np.diff(fa[:, ix["nrej_cum"]]) >= 0) and np.all(fa[:, ix["in_eff"]] == 1.0)       # not biasdrift: whole post-init window
    d = fa[:, ix["dgap"]]; assert np.isfinite(d).any() and np.nanmin(d) >= 0                         # gap cell: distance to the last gap is recorded
    assert np.isnan(cells[1]["fork_arr"][:, ix["dgap"]]).all()                                      # no gaps in the baseline
    # file round trip as written by scripts/c2_run.py
    np.savez_compressed(tmp_path / "w.npz", cols=np.array(c2.FORK_COLS), **{"gap:2@cal": fa})
    c["fork_file"] = "w.npz"; c["fork_key"] = "gap:2@cal"
    cols, a2 = an.load_forks(tmp_path, c); assert cols == c2.FORK_COLS and np.array_equal(a2, fa, equal_nan=True)
    prof = an.gap_profile(fa, cells[1]["fork_arr"], cols, T=10); assert sum(r[2] for r in prof) <= len(fa)


def test_effective_window_for_biasdrift(world):
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    p = c2.prepare(world, c2.fault("biasdrift", 16)); assert p["ok"]
    r = c2.run_filter(p, 1.0, **kw)
    assert r["stats_win"]["bias"]["n_upd"] < r["stats_win"]["init"]["n_upd"]
    t_eff = world.tr["t0"] + c2.BIAS_ONSET + c2.BIAS_RAMP
    fa = r["fork_arr"]; ix = {k: i for i, k in enumerate(c2.FORK_COLS)}
    assert np.array_equal(fa[:, ix["in_eff"]] == 1.0, fa[:, ix["t"]] + p["tt"][0] >= t_eff)


def _pair_cells(rng, nd=6, ns=12, sd_drive=0.3, sd_seed=0.1):
    out = []
    for d in range(nd):
        mu = 1.3 + rng.normal(0, sd_drive)
        for s in range(ns):
            out.append(dict(drive=f"d{d}", seed=s, label="base", setting="cal", cls="none", rv=1.0, cov={30: 0.9},
                            stats=dict(nis_mean=mu + rng.normal(0, sd_seed), along_mean=rng.normal(0, .05), corr_nis_speed=rng.normal(.1, .05))))
    return out


def test_paired_threshold_calibration_false_alarm_and_power():
    rng = np.random.default_rng(5)
    cells = _pair_cells(rng, nd=17, ns=14)
    thr = an.calibrate_pairs(cells, "cal", seeds=set(range(0, 7)))          # calibrate on seeds 0-6, check on the pairs of seeds 7-13
    assert thr["nis"]["n"] == 17 * 7 * 6 and abs(thr["nis"]["med"]) < 1e-9          # symmetric by construction
    fa = an.pair_false_alarm(cells, thr, "cal", seeds=set(range(7, 14)))
    for d in an.DETECTORS:
        for m in an.MODES:
            assert abs(fa[d][m] - 0.05) < 0.03, (d, m, fa[d][m])
    # same-world pairs: fault shifts NIS by +0.5 on top of the same noise -> rejected; zero shift -> never rejected
    fl = []
    for c in cells:
        if c["seed"] < 3:
            f = dict(c, label="x", cls="lever", stats=dict(c["stats"], nis_mean=c["stats"]["nis_mean"] + 0.5)); z = dict(c, label="y", cls="lever")
            fl += [f, z]
    allc = cells + fl
    p, lo, hi, n = an.paired_power(allc, thr, "x", "cal", "nis", "two"); assert p > 0.9 and n == 17
    assert an.paired_power(allc, thr, "y", "cal", "nis", "two")[0] == 0.0
    dd = an.paired_stat_deltas(allc, "x", "cal", "nis"); assert all(abs(v - 0.5) < 1e-9 for vs in dd.values() for v in vs)


def test_default_donor_rule_is_balanced():
    import inspect
    assert inspect.signature(c2.make_world).parameters["donor_rule"].default == "balanced"
    assert inspect.signature(c2.run_world).parameters["donor_rule"].default == "balanced"
