"""R2 simulator-side tests (design s8.4 items 1-5, 7-9 and the regression check (F)).  No raw dataset needed except the two tests marked `real_data` (skipped when data/gsdc2020 is absent).
Also provides, for scripts/r2_run.py --mode regress, the independent re-implementation of the wiring (`regress_F`, s8.3 (F)) and the biasdrift_late comparison of (A) (`regress_A_late`, s8.3 N3).
The independent implementation hard-codes the stream definition of design s2.2 (tag 20261127, components 1-7) and does NOT import r2.make_world_r2 / r2.impose_*_r2."""
import importlib.util
import json
import os
import subprocess
import sys
import textwrap
import zlib
from pathlib import Path
from unittest import mock

import numpy as np
import pytest

from coast import c2, r2
from coast.ekf import EKF
from coast.synth import resolve_mount, synth_imu, traj, truth_from_arrays
from coast.wls import gm_noise

ROOT = Path(__file__).resolve().parents[1]
RCAL = dict(pos=np.array([1.64, 1.74, 64.0]), vel=np.array([0.0115, 0.0121]))
KW = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
DRV = "2020-01-01-US-X-1"
HAVE_DATA = (ROOT / "data" / "gsdc2020" / "training").exists()
real_data = pytest.mark.skipif(not HAVE_DATA, reason="raw dataset not present")


def _pool():
    rng = np.random.default_rng(0)
    return {"2020-01-01": [rng.standard_normal((400, 2)) * 1.3], "2020-01-02": [rng.standard_normal((300, 2)) * 2.0, rng.standard_normal((300, 2))]}


def _script(name):
    sys.path.insert(0, str(ROOT / "scripts"))
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def _truth(t_end=420.0, stops=()):
    from conftest import make_path
    T, P, _, _ = make_path(t_end=t_end, stops=stops)
    return truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))


@pytest.fixture(scope="module")
def tr():
    return _truth()


@pytest.fixture(scope="module")
def tr_long():
    return _truth(t_end=1100.0)


def _world(tr, mode, seed=3, drv=DRV, **kw):
    return r2.make_world_r2(drv, "Pixel4", seed, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait", mode=mode, **kw)


def _c2world(tr, seed=3, drv=DRV):
    return c2.make_world(drv, "Pixel4", seed, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait")


@pytest.fixture(scope="module")
def w_old(tr):
    return _world(tr, "old")


@pytest.fixture(scope="module")
def w_new(tr):
    return _world(tr, "new")


@pytest.fixture(scope="module")
def prep_new(w_new):
    p = r2.prepare_r2(w_new, c2.fault()); assert p["ok"]; return p


# =============================================================================================================== 1. streams
def test_streams_reproducible_and_distinct():
    a = r2.streams("new", "d1", 7003); b = r2.streams("new", "d1", 7003)
    for c in range(1, 8):
        assert np.array_equal(a.rng(c).standard_normal(50), b.rng(c).standard_normal(50))          # same (drive, seed, comp) -> same draw
        assert np.array_equal(a.rng(c).standard_normal(50), a.rng(c).standard_normal(50))          # every call rebuilds the generator (levels of a world share one stream)
    assert a.rng(2) is not a.rng(2)
    keys = [(d, s, c) for d in ("d1", "d2") for s in (7003, 7004) for c in range(1, 8)]
    draws = [tuple(r2.new_rng(*k).standard_normal(8)) for k in keys]
    assert len(set(draws)) == len(keys)                                                             # all different
    assert np.array_equal(r2.streams("new", "d1", 7003).imu_seed().generate_state(4), r2.seed_sequence("d1", 7003, 1).generate_state(4))
    with pytest.raises(ValueError):
        r2.streams("bogus", "d1", 1)


def test_streams_new_matches_hardcoded_definition():
    drv, seed = "2020-05-14-US-MTV-1", 7004
    for comp in range(1, 8):
        ref = np.random.default_rng(np.random.SeedSequence([20261127, seed, zlib.crc32(drv.encode()), comp])).standard_normal(16)
        assert np.array_equal(r2.streams("new", drv, seed).rng(comp).standard_normal(16), ref)
    assert r2.R2_TAG == 20261127


def test_streams_old_mode_equals_run1_construction():
    s = 1000; st = r2.streams("old", "whatever", s)
    assert st.imu_seed() == s and isinstance(st.imu_seed(), int)
    assert np.array_equal(st.rng(1).standard_normal(5), np.random.default_rng(s).standard_normal(5))
    g = st.rng(2)
    assert st.rng(3) is g and st.rng(4) is g                                                        # components 2, 3, 4: the SAME Generator object
    assert np.array_equal(g.standard_normal(7), np.random.default_rng([s, 7001]).standard_normal(7))
    for comp, key in ((5, 7003), (6, 7002), (7, 7004)):
        assert np.array_equal(st.rng(comp).standard_normal(5), np.random.default_rng([s, key]).standard_normal(5))
        assert st.rng(comp) is not st.rng(comp)
    # in old mode the stream does not depend on the drive
    assert np.array_equal(r2.streams("old", "a", s).rng(5).standard_normal(5), r2.streams("old", "b", s).rng(5).standard_normal(5))


# =============================================================================================================== 2. old-mode world and injectors == c2
def test_old_mode_world_equals_c2_make_world(tr, w_old):
    w0 = _c2world(tr)
    for k in ("A0", "G0", "boot", "zn", "vn", "Tc", "pc", "vc", "th_c"):
        assert np.array_equal(getattr(w0, k), getattr(w_old, k)), k
    assert w0.donor == w_old.donor and w0.mount == w_old.mount and w0.rng_fault_seed == w_old.rng_fault_seed
    for k in ("ba", "bg", "th", "t"):
        assert np.array_equal(w0.tru[k], w_old.tru[k])


def test_old_mode_injectors_equal_c2(tr, w_old):
    w0 = _c2world(tr)
    for v in (0.5, 2.0, 4.0):
        assert w0.seed == w_old.seed and r2.gap_starts_r2(w_old, v) == c2.gap_starts(w0, v)
    faults = [c2.fault(), c2.fault("delay", 0.5), c2.fault("delay", 0.001), c2.fault("biasdrift", 16), c2.fault("biasdrift", 3), c2.fault("gap", 2.0), c2.fault("gap", 4.0),
              c2.fault("colorR", 45.0), c2.fault("lever", 8.0), c2.fault("offset", 4.0), c2.fault("rscale", 2.5), c2.fault("qscale", 0.3), c2.fault("transpose", 1), c2.fault("yaw90", 1)]
    for f in faults:
        A0, G0 = c2.impose_imu(w0, f); A1, G1 = r2.impose_imu_r2(w_old, f)
        assert np.array_equal(A0, A1) and np.array_equal(G0, G1), f["label"]
        P0, V0 = c2.impose_gnss(w0, f); P1, V1, sh = r2.impose_gnss_r2(w_old, f)
        assert np.array_equal(P0, P1) and np.array_equal(V0, V1), f["label"]
        # shift: lever / offset displacement, zero otherwise
        if f["cls"] in ("lever", "offset"):
            n = w_old.boot
            assert np.allclose(P1[:, :2] - w_old.pc[:, :2] - n, sh, atol=1e-12, rtol=0) and np.abs(sh).max() > 0.1
        else:
            assert not sh.any() and sh.shape == (len(w_old.Tc), 2)


def test_new_mode_world_differs_between_drives_and_from_old(tr, w_new, w_old):
    wb = _world(tr, "new", drv="2020-01-01-US-X-2")
    for k in ("boot", "zn", "vn"):
        assert not np.array_equal(getattr(w_new, k), getattr(wb, k))
    assert not np.array_equal(w_new.tru["ba"], wb.tru["ba"]) and not np.array_equal(w_new.tru["ba"], w_old.tru["ba"])
    assert not np.array_equal(w_new.boot, w_old.boot)
    assert w_new.donor == w_old.donor                                                              # the balanced donor rule is unchanged
    # old mode: two drives with the same seed share the IMU noise stream and the vertical / velocity noise (run 1 behaviour), new mode does not
    woa, wob = _world(tr, "old"), _world(tr, "old", drv="2020-01-01-US-X-2")
    assert np.array_equal(woa.tru["ba"], wob.tru["ba"]) and np.array_equal(woa.zn, wob.zn)


# =============================================================================================================== 3. run_filter_r2 == c2.run_filter (old mode)
def _same_run(r0, r1):
    return (r0["stats"] == r1["stats"] and r0["stats_win"] == r1["stats_win"] and len(r0["forks"]) == len(r1["forks"])
            and np.array_equal(r0["fork_arr"], r1["fork_arr"][:, :len(c2.FORK_COLS)], equal_nan=True))


@pytest.mark.parametrize("flt,gate", [(c2.fault(), True), (c2.fault("gap", 4.0), True), (c2.fault("biasdrift", 16), True), (c2.fault("lever", 8.0), False), (c2.fault("qscale", 0.3), True),
                                      (c2.fault("colorR", 45.0), True)])
def test_run_filter_old_mode_bitwise_equals_c2_and_series_switch_is_inert(tr, w_old, flt, gate):
    w0 = _c2world(tr); p0 = c2.prepare(w0, flt); p1 = r2.prepare_r2(w_old, flt)
    assert p0["ok"] == p1["ok"] and np.array_equal(p0["Pc"], p1["Pc"]) and np.array_equal(p0["Ai"], p1["Ai"]) and p0["init"] == p1["init"]
    r0 = c2.run_filter(p0, 1.0, gate=gate, **KW)
    r1 = r2.run_filter_r2(p1, 1.0, gate=gate, series=True, **KW); r1b = r2.run_filter_r2(p1, 1.0, gate=gate, series=False, **KW)
    assert _same_run(r0, r1) and _same_run(r0, r1b) and np.array_equal(r1["fork_arr"], r1b["fork_arr"], equal_nan=True)
    assert r1b["series"] is None and r1["series"]["x"].shape == (r1["n_epoch"], len(r2.SERIES_COLS))
    assert r1["fork_arr"].shape[1] == 41 and len(r2.FORK_COLS_R2) == 41
    nf = r2.run_filter_r2(p1, 1.0, gate=gate, forks=False, series=False, **KW)                      # forks off: statistics unchanged
    assert nf["stats"] == r0["stats"] and nf["stats_win"] == r0["stats_win"] and nf["forks"] == []


def test_fork_extra_columns_t_abs_and_trP(prep_new):
    run = r2.run_filter_r2(prep_new, 1.0, **KW); fa = run["fork_arr"]; cols = list(r2.FORK_COLS_R2)
    t, t_abs = fa[:, cols.index("t")], fa[:, cols.index("t_abs")]
    assert np.allclose(t_abs, t + prep_new["tt"][0], atol=1e-6, rtol=0) and (np.diff(t_abs) > 0).all()
    Ts = [T for T in c2.KEEP_T if T <= KW["T_out"]]                                                 # the synthetic run only forks T_out = 30 s
    trp = fa[:, [cols.index(f"trP{T}") for T in Ts]]
    assert trp.shape[1] == 6 and np.isfinite(trp).all() and (trp > 0).all() and (np.diff(trp, axis=1) > -1e-9).all()     # the covariance does not shrink during an outage
    assert np.isnan(fa[:, [cols.index(f"trP{T}") for T in c2.KEEP_T if T > KW["T_out"]]]).all()


# =============================================================================================================== 4. series
@pytest.fixture(scope="module")
def run64(prep_new):
    return r2.run_filter_r2(prep_new, 1.0, keep64=True, **KW)


def test_series_format_and_self_consistency(run64, prep_new):
    s = run64["series"]; n = run64["n_epoch"]
    assert s["t"].dtype == np.float64 and s["ci"].dtype == np.int32 and s["s"].dtype == np.int8 and s["x"].dtype == np.float32 and s["x"].shape == (n, 32)
    assert len(r2.SERIES_COLS) == 32 and (np.diff(s["t"]) > 0).all() and (np.diff(s["ci"]) == 1).all()
    assert set(np.unique(s["s"])) <= {0, 1, 2}
    # the float32 matrix is the float64 one cast
    assert np.array_equal(run64["x64"].astype(np.float32), s["x"], equal_nan=True)
    # series mean == stats_win (design s5.8 item 1): already enforced inside run_filter_r2; repeat explicitly on the stored float32 values (relative 1e-6)
    for name, t0 in (("init", run64["t_stat0"]), ("bias", run64["t_eff0"])):
        m = (s["s"] == 1) & (s["t"] >= t0)
        assert m.sum() == run64["stats_win"][name]["n_upd"]
        assert np.isclose(s["x"][m, 0].astype(np.float64).mean(), run64["stats_win"][name]["nis_mean"], rtol=1e-6)
    # the self-check raises when the series disagrees
    sw = {k: dict(v) for k, v in run64["stats_win"].items()}; sw["init"]["nis_mean"] += 1e-12
    with pytest.raises(r2.SeriesSelfCheckError):
        r2._self_check(run64["nis64"][:, 0], s["t"], s["s"], run64["t_stat0"], run64["t_eff0"], sw)


def test_series_identity_nu_equals_n_minus_e(w_new, run64, prep_new):
    X = run64["x64"]; ix = {c: i for i, c in enumerate(r2.SERIES_COLS)}; ci = run64["series"]["ci"]
    nu = X[:, [ix["nu_E"], ix["nu_N"]]]; ep = X[:, [ix["ep_E"], ix["ep_N"]]]; sh = X[:, [ix["shift_E"], ix["shift_N"]]]
    n_meas = prep_new["Pc"][ci, :2] - w_new.pc[ci, :2] - prep_new["shift"][ci]                    # measurement noise computed from the world, independent of the filter
    assert np.allclose(nu + ep - sh, n_meas, atol=1e-12, rtol=0)
    assert np.array_equal(sh, prep_new["shift"][ci])


def test_series_offset_shift_removed(w_new):
    flt = c2.fault("offset", 16.0); p = r2.prepare_r2(w_new, flt); assert p["ok"]
    rb = r2.run_filter_r2(r2.prepare_r2(w_new, c2.fault()), 1.0, keep64=True, forks=False, **KW); ro = r2.run_filter_r2(p, 1.0, keep64=True, forks=False, **KW)
    ix = {c: i for i, c in enumerate(r2.SERIES_COLS)}
    def med(r, shifted):
        X = r["x64"]; m = r["series"]["s"] == 1; late = r["series"]["t"] > r["t_stat0"]
        e = X[:, [ix["ep_E"], ix["ep_N"]]] - (X[:, [ix["shift_E"], ix["shift_N"]]] if shifted else 0.0)
        return float(np.median(np.linalg.norm(e[m & late], axis=1)))
    assert np.allclose(np.linalg.norm(ro["x64"][:, [ix["shift_E"], ix["shift_N"]]], axis=1), 16.0)
    assert med(ro, False) > 8.0                                                                    # the filter state follows the shifted measurement: ep is about the shift
    assert med(ro, True) < 3.0 * max(med(rb, True), 1.0)                                          # ep - shift is of the order of the baseline's ep


def test_series_status_values_0_1_2(prep_new, monkeypatch):
    r = r2.run_filter_r2(prep_new, 1.0, forks=False, **KW); assert set(np.unique(r["series"]["s"])) <= {0, 1, 2} and 1 in set(np.unique(r["series"]["s"]))
    ng = r2.run_filter_r2(prep_new, 1.0, gate=False, forks=False, **KW); assert set(np.unique(ng["series"]["s"])) == {1}
    monkeypatch.setattr(c2, "GATE_NIS", 0.02)                                                      # almost every update is gated out -> status 0, and a forced acceptance (2) after MAXREJ
    t = r2.run_filter_r2(prep_new, 1.0, forks=False, **KW); s = t["series"]["s"]
    assert {0, 2} <= set(np.unique(s))
    for i in np.flatnonzero(s == 2):                                                               # a forced acceptance always follows exactly MAXREJ gated-out updates
        assert i >= c2.MAXREJ and (s[i - c2.MAXREJ:i] == 0).all()
    X = t["series"]["x"]; ix = {c: i for i, c in enumerate(r2.SERIES_COLS)}
    assert np.isnan(X[s == 0][:, ix["rpos_E"]]).all() and np.isfinite(X[s != 0][:, ix["rpos_E"]]).all()
    assert np.isfinite(X[:, ix["nis_vel"]]).all() and np.isfinite(X[:, ix["nis_pos"]]).all()      # computed for every update, also for the gated ones
    # statistics only count status 1 (here none after burn-in, or a handful): n_upd equals the count of status-1 updates
    m = (s == 1) & (t["series"]["t"] >= t["t_stat0"]); assert m.sum() == t["stats"]["n_upd"]


def test_series_S_elements_recompute_nis_and_rho(run64):
    X = run64["x64"]; ix = {c: i for i, c in enumerate(r2.SERIES_COLS)}
    nu = X[:, [ix["nu_E"], ix["nu_N"]]]; See, Snn, Sen = X[:, ix["S_EE"]], X[:, ix["S_NN"]], X[:, ix["S_EN"]]
    det = See * Snn - Sen ** 2
    nis = (nu[:, 0] ** 2 * Snn - 2 * nu[:, 0] * nu[:, 1] * Sen + nu[:, 1] ** 2 * See) / det
    assert np.allclose(nis, X[:, ix["nis_pos"]], rtol=1e-9, atol=0)
    nis32 = run64["series"]["x"].astype(np.float64)[:, ix["nis_pos"]]
    X32 = run64["series"]["x"].astype(np.float64)
    nis_from32 = ((X32[:, ix["nu_E"]] ** 2 * X32[:, ix["S_NN"]] - 2 * X32[:, ix["nu_E"]] * X32[:, ix["nu_N"]] * X32[:, ix["S_EN"]] + X32[:, ix["nu_N"]] ** 2 * X32[:, ix["S_EE"]])
                  / (X32[:, ix["S_EE"]] * X32[:, ix["S_NN"]] - X32[:, ix["S_EN"]] ** 2))
    assert np.max(np.abs(nis_from32 - nis32) / np.maximum(nis32, 1e-12)) < 1e-5                    # design s5.8 item 3 (float32 storage)
    # rho = tr(H P H')_EN / tr(R_p)_EN: S_EE + S_NN - rv * tr(R_cal,EN) is positive and small
    hph = See + Snn - 1.0 * (RCAL["pos"][0] + RCAL["pos"][1])
    assert (hph > 0).all() and np.median(hph) < RCAL["pos"][0] + RCAL["pos"][1]


def test_residual_identities_three_dim_and_five_dim(prep_new):
    """Design s8.4 item 4 (N1): checked in memory on the filter's own updates.  Position update (3-D): r = Pc - p+ = Rp S^-1 nu; r^T (Rp S^-1 Rp)^-1 r = nu^T S^-1 nu = 3-D NIS;
    nu^T S^-1 nu = r^T Rp^-1 r + dx^T P^-1 dx.  After both updates the 5-D residual r5 = V S5^-1 nu5 and r5^T (V S5^-1 V)^-1 r5 = 3-D position NIS + velocity NIS (chain rule).
    NOT checked (not equal by construction): the stored 2-D rpos = R S^-1 nu, and the 2-D east-north version equal to nis_pos."""
    log = []

    class Spy(EKF):
        def update(s, z, H, Rm):
            P = s.P.copy(); p0 = s.p.copy(); v0 = s.v.copy()
            super().update(z, H, Rm)
            log.append(dict(H=H.copy(), Rm=Rm.copy(), z=z.copy(), P=P, p0=p0, v0=v0, p1=s.p.copy(), v1=s.v.copy()))
    with mock.patch.object(r2, "EKF", Spy):
        r2.run_filter_r2(prep_new, 1.0, forks=False, series=False, **KW)
    w = prep_new["w"]; Rp = np.diag(w.rcal["pos"]); Rv = np.diag(w.rcal["vel"]); n = 0; worst = dict(r=0.0, nis=0.0, dec=0.0, r5=0.0, chain=0.0)
    for a, b in zip(log[:-1], log[1:]):
        if a["H"].shape[0] != 3 or b["H"].shape[0] != 2:
            continue
        P, H = a["P"], a["H"]; z = a["z"]; S = H @ P @ H.T + Rp; Si = np.linalg.inv(S)
        r = z - (a["p1"] - a["p0"])                                                             # Pc - p+ with Pc = z + p0
        worst["r"] = max(worst["r"], np.linalg.norm(r - Rp @ Si @ z) / np.linalg.norm(r))
        nis3 = float(z @ Si @ z)
        worst["nis"] = max(worst["nis"], abs(float(r @ np.linalg.solve(Rp @ Si @ Rp, r)) - nis3) / nis3)
        dx = P @ H.T @ Si @ z
        worst["dec"] = max(worst["dec"], abs(nis3 - (float(r @ np.linalg.solve(Rp, r)) + float(dx @ np.linalg.solve(P, dx)))) / nis3)
        # 5-D: nu5 = [z; Vm - v0], Vm = zv + v+ (zv = b["z"] is Vm - v after the position update)
        Vm = b["z"] + a["v1"][:2]; zv0 = Vm - a["v0"][:2]; nu5 = np.r_[z, zv0]
        H5 = np.vstack([H, b["H"]]); V = np.zeros((5, 5)); V[:3, :3] = Rp; V[3:, 3:] = Rv
        S5 = H5 @ P @ H5.T + V; S5i = np.linalg.inv(S5)
        r5 = np.r_[z - (b["p1"] - a["p0"]), Vm - b["v1"][:2]]
        worst["r5"] = max(worst["r5"], np.linalg.norm(r5 - V @ S5i @ nu5) / np.linalg.norm(r5))
        Sv = b["H"] @ b["P"] @ b["H"].T + Rv; nis_v = float(b["z"] @ np.linalg.solve(Sv, b["z"]))
        worst["chain"] = max(worst["chain"], abs(float(nu5 @ S5i @ nu5) - (nis3 + nis_v)) / (nis3 + nis_v), abs(float(r5 @ np.linalg.solve(V @ S5i @ V, r5)) - (nis3 + nis_v)) / (nis3 + nis_v))
        n += 1
    assert n > 100
    assert worst["r"] < 1e-8 and worst["nis"] < 1e-8 and worst["r5"] < 1e-8 and worst["chain"] < 1e-8, worst
    assert worst["dec"] < 1e-6, worst                                                              # P^-1 is ill-conditioned (entries over many decades): looser bound


# =============================================================================================================== 5. plan, biasdrift_late, rfix
def _strip_new(plan):
    out = []
    for flt, st in plan:
        if flt["label"] == f"delay:{r2.TINY_DELAY:g}" or flt["cls"] == r2.LATE_CLS:
            continue
        st = [s for s in st if s != "rfix"]
        if flt["cls"] == "qscale" and flt["val"] in r2.Q_LOW_LEVELS:
            st = [s for s in st if s not in ("cons", "rstar")]
        out.append((flt["label"], st))
    return out


def test_plan_r2_stripped_equals_plan_formal():
    c2_run = _script("c2_run")
    old = [(f["label"], list(s)) for f, s in c2_run.plan_formal()]
    assert _strip_new(r2.plan_r2()) == old
    plan = r2.plan_r2(); n = sum(len(s) for _, s in plan)
    assert n == r2.PLAN_CELLS_FAULT == 100 and sum(len(s) for _, s in old) == 85 and len({f["label"] for f, _ in plan}) == len(plan) == 42
    assert sum(len(s) for _, s in r2.plan_baseline_r2()) == r2.PLAN_CELLS_BASELINE == 6
    labs = {f["label"]: s for f, s in plan}
    assert labs["delay:0.001"] == ["cal"] and labs["biasdrift_late:6"] == ["cal"] and labs["biasdrift_late:16"] == ["cal"]
    rf = sorted(l for l, s in labs.items() if "rfix" in s); assert rf == sorted(["base", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "qscale:0.1", "qscale:0.3", "delay:0.5"])
    for l in ("qscale:0.1", "qscale:0.3"):
        assert {"cal", "cons", "rstar", "rfix"} == set(labs[l])


def test_biasdrift_late_on_curve(tr_long):
    w = _world(tr_long, "new"); A0 = w.A0
    A, G = r2.impose_imu_r2(w, c2.fault(r2.LATE_CLS, 16)); t = A0[:, 0] / 1e3 - w.tr["t0"]
    d = A[:, 1:4] - A0[:, 1:4]; dg = G[:, 1:4] - w.G0[:, 1:4]
    assert not d[t < 800.0].any() and not dg[t < 800.0].any()                                       # nothing before t_on
    assert d[t > 861.0].any()
    aa, ag = c2.bias_amplitudes(16.0); rng = np.random.default_rng(np.random.SeedSequence([20261127, 3, zlib.crc32(DRV.encode()), 6]))
    ph_a = rng.uniform(0, 2 * np.pi, 3); ph_g = rng.uniform(0, 2 * np.pi, 3)
    on = np.clip((t - 800.0) / 60.0, 0, 1)[:, None]
    assert np.array_equal(d, (A0[:, 1:4] + on * aa * np.sin(2 * np.pi * t[:, None] / 600.0 + ph_a)) - A0[:, 1:4])
    # same phases as the ordinary biasdrift of the same world; ramp: halfway at 830 s
    Ab, _ = r2.impose_imu_r2(w, c2.fault("biasdrift", 16)); db = Ab[:, 1:4] - A0[:, 1:4]
    full = t > 861.0
    assert np.allclose(d[full], db[full], atol=1e-12, rtol=0) and (db[t < 299.0] == 0).all()
    i = int(np.argmin(np.abs(t - 830.0)))
    assert np.allclose(d[i], 0.5 * aa * np.sin(2 * np.pi * t[i] / 600.0 + ph_a), atol=1e-12)
    # t_eff0 / in_eff boundary at 860 s
    p = r2.prepare_r2(w, c2.fault(r2.LATE_CLS, 16)); assert p["ok"]
    run = r2.run_filter_r2(p, 1.0, **KW); assert run["t_eff0"] == max(run["t_stat0"], w.tr["t0"] + 860.0)
    fa = run["fork_arr"]; cols = list(r2.FORK_COLS_R2); ie = fa[:, cols.index("in_eff")]; ta = fa[:, cols.index("t_abs")]
    assert ((ta >= run["t_eff0"]) == (ie == 1)).all() and ie.min() == 0 and ie.max() == 1


def test_rfix_is_positionally_and_velocity_scaled_run(prep_new):
    assert r2.R_SETTINGS_R2 == {"cal": 1.0, "cons": 4.0, "rfix": 0.55}
    r_fix = r2.run_filter_r2(prep_new, r2.R_SETTINGS_R2["rfix"], **KW); r_cal = r2.run_filter_r2(prep_new, 1.0, **KW)
    assert _same_run(c2.run_filter(prep_new, 0.55, **KW), r_fix) and r_fix["stats"] != r_cal["stats"]
    # the S matrix at the first update contains Rp = rv * R_cal (position 3 axes): S_UU(first) differs between the two runs by 0.45 * 64 (P_zz is the same: same history up to the first update)
    ix = list(r2.SERIES_COLS).index("S_UU"); d = r_cal["series"]["x"][0, ix] - r_fix["series"]["x"][0, ix]
    assert abs(d - 0.45 * RCAL["pos"][2]) < 1e-3 * RCAL["pos"][2]


def test_run_world_old_mode_equals_c2_run_world(tr):
    plan = [(c2.fault(), ["cal", "rstar", "cons"]), (c2.fault("gap", 4.0), ["cal"]), (c2.fault("delay", 0.001), ["cal"]), (c2.fault("lever", 8.0), ["cal", "cal_ng"])]
    cc = c2.run_world(DRV, "Pixel4", 3, plan, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait", **KW)
    out = r2.run_world_r2(DRV, "Pixel4", 3, plan, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait", mode="old", nofork_labels=(), **KW)
    assert len(cc) == len(out["cells"]) == 7
    runner = _script("r2_run")
    for c, r in zip(cc, out["cells"]):
        key = f"{c['label']}@{c['setting']}"
        assert (c["label"], c["setting"]) == (r["label"], r["setting"])
        nb, md, nf = runner.compare_A(c, r, out["forks"][key])
        assert nb == 0 and md == 0.0 and nf > 20, key
    assert out["cells"][1]["rstar_nev"] >= 1 and set(out["series"]) == set(out["forks"]) == {f"{c['label']}@{c['setting']}" for c in cc}
    # the nofork cell: no fork key, same statistics as with forks
    out2 = r2.run_world_r2(DRV, "Pixel4", 3, [(c2.fault("delay", 0.001), ["cal"])], pool=_pool(), rcal=RCAL, truth=tr, mount="portrait", mode="old", **KW)
    assert out2["forks"] == {} and "fork_key" not in out2["cells"][0] and out2["cells"][0]["stats"] == cc[4]["stats"] and out2["cells"][0]["nfork"] == 0


# =============================================================================================================== regression (E), (F), (A late)
def test_E_generators_and_components(tr):
    runner = _script("r2_run")
    e = runner.check_E_generators(["d-a", "d-b", "d-c"], [7003, 7004, 7005])
    assert e["pairs"] == 63 and e["n_equal"] == 0 and e["n_corr_fail"] == 0 and e["max_abs_corr"] < runner.E_CORR_MAX
    wn = [_world(tr, "new", drv=d) for d in (DRV, "2020-01-01-US-X-2")]; wo = [_world(tr, "old", drv=d) for d in (DRV, "2020-01-01-US-X-2")]
    assert runner.equal_components(*wn) == []                                                      # new mode: no component equal across drives
    assert 1 in runner.equal_components(*wo) and 3 in runner.equal_components(*wo)                 # old mode: the check can fail (IMU stream and vertical noise shared)
    # the check has teeth: it flags two identical worlds
    assert runner.equal_components(wn[0], wn[0]) == [1, 2, 3, 4, 5, 6, 7]


def _ss(drv, seed, comp):
    return np.random.SeedSequence([20261127, seed, zlib.crc32(drv.encode()), comp])               # design s2.2, hard-coded on purpose


def _cnt(acc, a, b):
    """acc = [fields, bad, maxdiff]"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    acc[0] += a.size
    if a.shape != b.shape:
        acc[1] += 1; acc[2] = float("inf"); return
    bad = ~((a == b) | (np.isnan(a) & np.isnan(b)))
    acc[1] += int(bad.sum())
    if bad.any():
        acc[2] = max(acc[2], float(np.max(np.abs(a[bad] - b[bad]))))


def regress_F(drv, ph, seed, *, pool, rcal, t_off, tend=1500.0, truth=None, mount="asym"):
    """Design s8.3 (F): a separate implementation of the s2.2 table (components 1-7) recomputes one world and its fault injections; compared bit for bit with r2.make_world_r2 /
    r2.gap_starts_r2 / r2.impose_imu_r2 / r2.impose_gnss_r2 (new mode).  Does not call r2.make_world_r2 / impose_* to build the expected values.  -> dict(fields, bad, max_diff)."""
    acc = [0, 0, 0.0]
    tr_ = dict(truth) if truth is not None else c2.load_truth_span(drv, ph, tend, t_off=t_off)
    if truth is not None and tend:
        tr_["t1"] = min(tr_["t1"], tr_["t0"] + tend)
    mnt = resolve_mount(mount, f"{drv}/{ph}/{seed}")
    A0, G0, tru = synth_imu(tr_, _ss(drv, seed, 1), 1.0, 9.79, False, mnt, ba0sd=c2.WORLD_BA0SD, bg0sd=c2.WORLD_BG0SD)
    Tc = np.arange(np.ceil(tr_["t0"] + 10), np.floor(tr_["t1"] - 1), 1.0); n = len(Tc)
    pc, vc, _ = traj(tr_, Tc)
    th_c = tru["th"][np.clip(np.round((Tc - tru["t"][0]) * 200.0).astype(int), 0, len(tru["th"]) - 1)]
    dates = sorted(d for d in pool if d != drv[:10]) or sorted(pool); donor = dates[(zlib.crc32(drv.encode()) + seed) % len(dates)]
    boot = c2.block_bootstrap(np.random.default_rng(_ss(drv, seed, 2)), n, pool[donor])
    zn = np.random.default_rng(_ss(drv, seed, 3)).standard_normal(n) * c2.SIG_PZ
    vn = c2.vel_noise(np.random.default_rng(_ss(drv, seed, 4)), n, np.sqrt(rcal["vel"]))
    w = r2.make_world_r2(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, truth=truth, t_off=t_off, mount=mount, mode="new")
    for a, b in ((A0, w.A0), (G0, w.G0), (boot, w.boot), (zn, w.zn), (vn, w.vn), (Tc, w.Tc), (pc, w.pc)):
        _cnt(acc, a, b)
    acc[0] += 1; acc[1] += int(donor != w.donor)
    # component 5: gap starts
    for v in (0.5, 4.0):
        rng = np.random.default_rng(_ss(drv, seed, 5)); s = tr_["t0"] + 100.0; gaps = []
        while True:
            s += rng.exponential(60.0)
            if s > tr_["t1"]:
                break
            gaps.append(s); s += v
        _cnt(acc, gaps, r2.gap_starts_r2(w, v))
        A, G = r2.impose_imu_r2(w, c2.fault("gap", v)); keep = np.ones(len(A0), bool); t = A0[:, 0] / 1e3
        for g0 in gaps:
            keep &= ~((t >= g0) & (t < g0 + v))
        _cnt(acc, A0[keep], A); _cnt(acc, G0[keep], G)
    # component 6: bias phases (both onsets), delay
    for cls, onset in (("biasdrift", 300.0), (r2.LATE_CLS, 800.0)):
        for k in (6.0, 16.0):
            aa, ag = c2.bias_amplitudes(k); rng = np.random.default_rng(_ss(drv, seed, 6)); pa = rng.uniform(0, 2 * np.pi, 3); pg = rng.uniform(0, 2 * np.pi, 3)
            t = A0[:, 0] / 1e3 - tr_["t0"]; on = np.clip((t - onset) / 60.0, 0, 1)[:, None]
            Ae = A0.copy(); Ge = G0.copy(); Ae[:, 1:4] += on * aa * np.sin(2 * np.pi * t[:, None] / 600.0 + pa); Ge[:, 1:4] += on * ag * np.sin(2 * np.pi * t[:, None] / 900.0 + pg)
            A, G = r2.impose_imu_r2(w, c2.fault(cls, k)); _cnt(acc, Ae, A); _cnt(acc, Ge, G)
    Ae = A0.copy(); Ge = G0.copy(); Ae[:, 0] += 0.5e3; Ge[:, 0] += 0.5e3
    A, G = r2.impose_imu_r2(w, c2.fault("delay", 0.5)); _cnt(acc, Ae, A); _cnt(acc, Ge, G)
    # GNSS: base, rscale, colored R (component 7), lever, offset
    def gnss(noise, s=1.0, extra=(0.0, 0.0)):
        P = pc.copy(); P[:, :2] += noise; P[:, 2] += zn * s; P[:, 0] += extra[0]; P[:, 1] += extra[1]; return P, vc[:, :2] + vn * s
    P, V, sh = r2.impose_gnss_r2(w, c2.fault()); Pe, Ve = gnss(boot); _cnt(acc, Pe, P); _cnt(acc, Ve, V); _cnt(acc, np.zeros((n, 2)), sh)
    P, V, sh = r2.impose_gnss_r2(w, c2.fault("rscale", 2.5)); Pe, Ve = gnss(boot * 2.5, 2.5); _cnt(acc, Pe, P); _cnt(acc, Ve, V)
    for tau in (5.0, 45.0):
        g = gm_noise(n, 1.0, tau, np.random.default_rng(_ss(drv, seed, 7)), dim=2) * boot.std(0)
        P, V, sh = r2.impose_gnss_r2(w, c2.fault("colorR", tau)); Pe, Ve = gnss(np.sqrt(0.5) * boot + np.sqrt(0.5) * g); _cnt(acc, Pe, P); _cnt(acc, Ve, V)
    lx, ly = 0.8 * 8.0, 0.6 * 8.0; cs, sn = np.cos(th_c), np.sin(th_c); she = np.c_[cs * lx - sn * ly, sn * lx + cs * ly]
    P, V, sh = r2.impose_gnss_r2(w, c2.fault("lever", 8.0)); Pe, Ve = gnss(boot, extra=(she[:, 0], she[:, 1])); _cnt(acc, Pe, P); _cnt(acc, she, sh)
    P, V, sh = r2.impose_gnss_r2(w, c2.fault("offset", 4.0)); Pe, Ve = gnss(boot, extra=(np.sqrt(0.5) * 4.0, np.sqrt(0.5) * 4.0)); _cnt(acc, Pe, P); _cnt(acc, np.full((n, 2), np.sqrt(0.5) * 4.0), sh)
    return dict(fields=acc[0], bad=acc[1], max_diff=acc[2])


def regress_A_late(drv, ph, seed, *, pool, rcal, t_off, tend=1500.0, truth=None, mount="asym", ks=(6, 16), **kw):
    """Design s8.3 (A), review N3: biasdrift_late of r2 (old mode) against c2.run_filter with c2.BIAS_ONSET temporarily patched to 800 s (a test-local replacement; c2.impose_imu has no
    onset parameter).  Also checks that in_eff switches at max(t_stat0, t0 + 860 s).  -> dict(cells, fields, bad, max_diff, boundary_ok)."""
    runner = _script("r2_run")
    w_c = c2.make_world(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, truth=truth, mount=mount, noise="boot", t_off=t_off, donor_rule="balanced")
    w_r = r2.make_world_r2(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, truth=truth, mount=mount, t_off=t_off, mode="old")
    nb = nf = 0; md = 0.0; ok = True
    for k in ks:
        with mock.patch.object(c2, "BIAS_ONSET", 800.0):
            p_c = c2.prepare(w_c, c2.fault("biasdrift", k)); run_c = c2.run_filter(p_c, 1.0, **kw); rec_c = c2.cell_record(p_c, "cal", 1.0, run_c)
        p_r = r2.prepare_r2(w_r, c2.fault(r2.LATE_CLS, k)); run_r = r2.run_filter_r2(p_r, 1.0, series=True, **kw); rec_r = c2.cell_record(p_r, "cal", 1.0, run_r)
        dn, dm, n = runner.compare_A(rec_c, rec_r, run_r["fork_arr"]); nb += dn; md = max(md, dm); nf += n
        ta = run_r["fork_arr"][:, list(r2.FORK_COLS_R2).index("t_abs")]; ie = run_r["fork_arr"][:, list(r2.FORK_COLS_R2).index("in_eff")]
        ok &= bool(run_r["t_eff0"] == max(run_r["t_stat0"], w_r.tr["t0"] + 860.0) and ((ta >= run_r["t_eff0"]) == (ie == 1)).all() and len(ta) > 0)
    return dict(cells=len(ks), fields=nf, bad=nb, max_diff=md, boundary_ok=bool(ok))


def test_F_independent_wiring_synthetic(tr):
    r = regress_F(DRV, "Pixel4", 3, pool=_pool(), rcal=RCAL, t_off=0.0, truth=tr, mount="portrait")
    assert r["bad"] == 0 and r["max_diff"] == 0.0 and r["fields"] > 100000
    # the check has teeth: a different tag gives mismatches
    with mock.patch.object(r2, "R2_TAG", 1):
        # r2.streams reads R2_TAG through seed_sequence at call time, so this changes the wired streams but not the hard-coded independent ones
        r_bad = regress_F(DRV, "Pixel4", 3, pool=_pool(), rcal=RCAL, t_off=0.0, truth=tr, mount="portrait")
    assert r_bad["bad"] > 0


def test_A_biasdrift_late_vs_patched_c2_synthetic(tr_long):
    r = regress_A_late(DRV, "Pixel4", 3, pool=_pool(), rcal=RCAL, t_off=0.0, truth=tr_long, mount="portrait", ks=(16,), **KW)
    assert r["cells"] == 1 and r["bad"] == 0 and r["max_diff"] == 0.0 and r["boundary_ok"] and r["fields"] > 100


@real_data
def test_F_independent_wiring_real_drive():
    runner = _script("r2_run"); pool, rcal, t_off, _ = runner.load_inputs()
    drv = c2.list_drives()[0]
    r = regress_F(drv, c2.pick_phone(drv), 1000, pool=pool, rcal=rcal, t_off=t_off[drv])
    assert r["bad"] == 0 and r["max_diff"] == 0.0


# =============================================================================================================== 7. resume / failure
def _tiny_plan():
    return [(c2.fault(), ["cal"]), (c2.fault("delay", r2.TINY_DELAY), ["cal"])]


def _world_fn(tr, calls, fail=()):
    runner = _script("r2_run")

    def fn(drv, seed):
        calls.append((drv, seed))
        if (drv, seed) in fail:
            raise RuntimeError(f"boom {drv} {seed}")
        return runner.process_world(drv, seed, "smoke", pool=_pool(), rcal=RCAL, t_off=0.0, truth=tr, ph="Pixel4", plan=_tiny_plan(), mount="portrait", **KW)
    return fn


def test_resume_atomic_files_and_failure_isolation(tr, tmp_path):
    runner = _script("r2_run"); worlds = [("2020-01-01-US-X-1", 7001), ("2020-01-01-US-X-1", 7002), ("2020-01-01-US-X-2", 7001)]
    calls = []
    nerr, ndone, _ = runner.run_shard(worlds, tmp_path, "smoke", world_fn=_world_fn(tr, calls, fail={worlds[1]}), log=lambda *a: None)
    assert (nerr, ndone) == (1, 2) and len(calls) == 3
    W = tmp_path / "worlds"; tag = lambda w: f"{w[0]}_s{w[1]}"
    assert runner.is_done(tmp_path, tag(worlds[0])) and runner.is_done(tmp_path, tag(worlds[2])) and not runner.is_done(tmp_path, tag(worlds[1]))
    assert not list(W.glob(f"{tag(worlds[1])}*")) and "boom" in (tmp_path / "errors" / f"{tag(worlds[1])}.txt").read_text()      # failed world: no file, traceback recorded
    # restart: only the unfinished world is computed; nothing finished is redone
    todo = [w for w in worlds if not runner.is_done(tmp_path, tag(w))]; calls2 = []
    nerr, ndone, _ = runner.run_shard(todo, tmp_path, "smoke", world_fn=_world_fn(tr, calls2), log=lambda *a: None)
    assert calls2 == [worlds[1]] and (nerr, ndone) == (0, 1) and all(runner.is_done(tmp_path, tag(w)) for w in worlds)
    assert not list(W.glob("*.tmp")) and not list(W.glob("*.tmp.*"))
    assert not (tmp_path / "errors" / f"{tag(worlds[1])}.txt").exists()                                  # the recomputed world is no longer reported as failed
    d = json.load(open(W / f"{tag(worlds[0])}.done"))
    assert set(d["files"]) == {f"{tag(worlds[0])}.jsonl", f"{tag(worlds[0])}.forks.npz", f"{tag(worlds[0])}.series.npz"} and d["n_cells"] == 2
    for name, info in d["files"].items():
        assert (W / name).stat().st_size == info["bytes"] and len(info["sha256"]) == 64 and len(info["digest"]) == 64
    # a crash in the middle of the renames leaves no .done and no .tmp; the world is redone on restart
    w4 = ("2020-01-01-US-X-2", 7002); real_replace = os.replace; cnt = {"n": 0}

    def flaky(a, b):
        cnt["n"] += 1
        if cnt["n"] == 2:
            raise OSError("disk gone")
        return real_replace(a, b)
    with mock.patch.object(runner.os, "replace", flaky):
        nerr, ndone, _ = runner.run_shard([w4], tmp_path, "smoke", world_fn=_world_fn(tr, []), log=lambda *a: None)
    assert nerr == 1 and not (W / f"{tag(w4)}.done").exists() and not runner.is_done(tmp_path, tag(w4)) and not list(W.glob(f"{tag(w4)}*.tmp*"))
    nerr, ndone, _ = runner.run_shard([w4], tmp_path, "smoke", world_fn=_world_fn(tr, []), log=lambda *a: None)
    assert nerr == 0 and runner.is_done(tmp_path, tag(w4))
    # the content of a file does not depend on the output being rewritten
    d2 = json.load(open(W / f"{tag(w4)}.done")); assert len(d2["files"]) == 3


def test_shard_selection_partitions_and_is_independent_of_n():
    runner = _script("r2_run"); worlds = runner.world_list(["b", "a", "c"], [3, 1, 2])
    assert worlds == sorted(worlds) and len(worlds) == 9
    for n in (1, 2, 3, 4, 10):
        parts = [runner.select_shard(worlds, i, n) for i in range(n)]
        assert sorted(sum(parts, [])) == worlds and all(len(set(p)) == len(p) for p in parts)
        assert all(worlds.index(w) % n == i for i, p in enumerate(parts) for w in p)
    with pytest.raises(ValueError):
        runner.select_shard(worlds, 3, 3)
    assert runner.parse_shard("3/10") == (3, 10)


# =============================================================================================================== 8. cross-process reproducibility, independent of the shard count
HELPER = textwrap.dedent('''
    import sys
    sys.path.insert(0, {src!r}); sys.path.insert(0, {scripts!r}); sys.path.insert(0, {tests!r})
    import numpy as np
    from conftest import make_path
    from coast import c2
    from coast.synth import truth_from_arrays
    import r2_run
    n_shards, out = int(sys.argv[1]), sys.argv[2]
    rng = np.random.default_rng(0)
    pool = {{"2020-01-01": [rng.standard_normal((400, 2)) * 1.3], "2020-01-02": [rng.standard_normal((300, 2)) * 2.0, rng.standard_normal((300, 2))]}}
    RCAL = dict(pos=np.array([1.64, 1.74, 64.0]), vel=np.array([0.0115, 0.0121]))
    T, P, _, _ = make_path(t_end=420.0, stops=()); tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    worlds = r2_run.world_list(["2020-01-03-US-X-1", "2020-01-03-US-X-2"], [7003, 7004, 7005, 7006])
    target = ("2020-01-03-US-X-2", 7004); j = worlds.index(target); i = j % n_shards
    assert target in r2_run.select_shard(worlds, i, n_shards)
    mine = r2_run.select_shard(worlds, i, n_shards)                                           # the WHOLE shard, in order: the target runs after other worlds of the same process
    plan = [(c2.fault(), ["cal", "rstar"]), (c2.fault("transpose", 1), ["cal"]), (c2.fault("gap", 4.0), ["cal"]), (c2.fault("lever", 8.0), ["cal"]), (c2.fault("delay", 0.001), ["cal"])]
    kw = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)
    fn = lambda d, s: r2_run.process_world(d, s, "smoke", pool=pool, rcal=RCAL, t_off=0.0, truth=tr, ph="Pixel4", plan=plan, mount="portrait", **kw)
    nerr, ndone, _ = r2_run.run_shard(mine, out, "smoke", world_fn=fn, log=lambda *a: None)
    print("shard", i, "of", n_shards, "world index", j, "errors", nerr, "done", ndone, "of", len(mine))
''')


def test_cross_process_content_digest_independent_of_shard_count(tmp_path):
    helper = tmp_path / "helper.py"
    helper.write_text(HELPER.format(src=str(ROOT / "src"), scripts=str(ROOT / "scripts"), tests=str(ROOT / "tests")))
    digests = {}
    for n in (2, 3):                                                                                # two different shard counts (parameters of the test, not constants of the code)
        out = tmp_path / f"n{n}"
        r = subprocess.run([sys.executable, "-I", str(helper), str(n), str(out)], capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
        assert r.returncode == 0, r.stderr[-2000:]
        d = json.load(open(out / "worlds" / "2020-01-03-US-X-2_s7004.done"))
        digests[n] = {k: v["digest"] for k, v in d["files"].items()}
        assert f"shard {5 % n} of {n} world index 5" in r.stdout
    assert digests[2] == digests[3] and len(set(digests[2].values())) == 3
    # the digest is a content digest: file bytes of the npz containers may differ, the content does not; a different seed gives a different digest
    runner = _script("r2_run")
    assert runner.r2.content_digest_npz(tmp_path / "n2" / "worlds" / "2020-01-03-US-X-2_s7004.series.npz") == digests[2]["2020-01-03-US-X-2_s7004.series.npz"]


# =============================================================================================================== 9. manifest / refusals
def _mk_root(tmp_path):
    root = tmp_path / "root"; (root / "sub").mkdir(parents=True)
    for name, txt in (("a.txt", "alpha"), ("sub/b.txt", "beta"), ("c3.txt", "c3 file"), ("c5.txt", "c5 file")):
        (root / name).write_text(txt)
    return root


def test_manifest_verification_and_refusals(tmp_path):
    runner = _script("r2_run"); frz = runner.FRZ; FZ = runner.FZ
    root = _mk_root(tmp_path); env = frz.current_env(); seeds = frz.registered_seeds()
    c3 = root / "c3_manifest.json"; c5 = root / "c5_manifest.json"
    sha3 = frz.write_manifest(str(root), str(c3), files=("c3.txt",), env=env); sha5 = frz.write_manifest(str(root), str(c5), files=("c5.txt",), env=env)
    man = root / "r2_manifest.json"
    sha = frz.write_manifest(str(root), str(man), files=("a.txt", "sub/b.txt"), pool_digest="POOL", env=env, seeds=seeds, c3_sha=sha3, c5_sha=sha5)
    extra = (("c3_manifest.json", sha3), ("c5_manifest.json", sha5))
    chk = lambda **k: runner.check_freeze(man, k.pop("sha", sha), pool_digest=k.pop("pool", "POOL"), root=root, extra=k.pop("extra", extra), env=k.pop("env", env), seeds=k.pop("seeds", seeds))
    assert chk() == []
    assert chk(sha="0" * 64)                                                                       # wrong recorded manifest sha
    assert chk(pool="OTHER")                                                                       # noise-pool digest differs
    assert chk(env=dict(env, numpy="0.0.0")) and chk(env=dict(env, python="2.7.18")) and chk(env=dict(env, scipy="0.0.0"))      # package versions
    assert chk(seeds=dict(seeds, fault=[1, 2, 3]))                                                 # seed sets differ from the frozen ones
    assert runner.check_freeze(root / "missing.json", sha, pool_digest="POOL", root=root, extra=extra, env=env, seeds=seeds)
    (root / "sub/b.txt").write_text("beta changed")                                                # a listed file changed
    assert any("changed: sub/b.txt" in p for p in chk())
    (root / "sub/b.txt").write_text("beta")
    assert chk() == []
    (root / "c5.txt").write_text("c5 edited")                                                      # a file of the C5 manifest changed
    assert any("c5.txt" in p for p in chk())
    (root / "c5.txt").write_text("c5 file")
    man.write_text(man.read_text().replace("POOL", "POOL"))                                        # same content: still verifies
    assert chk() == []
    man.write_text(man.read_text() + " ")                                                          # the manifest itself changed
    assert any("manifest sha256 differs" in p for p in chk())
    # seeds: formal / baseline only accept their own registered seeds, smoke refuses registered ones
    assert runner.check_seeds("formal", r2.FAULT_SEEDS) == [] and runner.check_seeds("baseline", r2.BASELINE_SEEDS) == []
    assert runner.check_seeds("formal", [3009]) and runner.check_seeds("baseline", [3003]) and runner.check_seeds("formal", [1000]) and runner.check_seeds("baseline", [5001])
    assert runner.check_seeds("smoke", [5001]) == [] and runner.check_seeds("smoke", [3003]) and runner.check_seeds("smoke", [3040])
    assert set(r2.FAULT_SEEDS) | set(r2.BASELINE_SEEDS) == set(range(3003, 3041)) and len(r2.REGISTERED_SEEDS) == 38 and r2.SMOKE_SEED not in r2.REGISTERED_SEEDS


def test_formal_and_baseline_refuse_to_start(tmp_path):
    runner = _script("r2_run")
    out = str(tmp_path / "o")
    for mode, seeds in (("formal", ["5001"]), ("baseline", ["3003"]), ("smoke", ["3003"])):
        with pytest.raises(SystemExit) as e:
            runner.main(["--mode", mode, "--out", out, "--seeds", *seeds])
        assert "REFUSED" in str(e.value)
    with pytest.raises(SystemExit) as e:                                                           # no manifest sha given
        runner.main(["--mode", "formal", "--out", out])
    assert "REFUSED" in str(e.value)
    with pytest.raises(SystemExit) as e:                                                           # manifest sha given but no manifest exists
        runner.main(["--mode", "baseline", "--out", out, "--manifest", str(tmp_path / "nope.json"), "--manifest-sha", "0" * 64])
    assert "REFUSED" in str(e.value) and "manifest missing" in str(e.value)
    with pytest.raises(SystemExit) as e:                                                           # the real, not yet written, R2 manifest
        runner.main(["--mode", "formal", "--out", out, "--manifest-sha", "0" * 64])
    assert "REFUSED" in str(e.value)
    assert not (tmp_path / "o" / "worlds").exists() or not list((tmp_path / "o" / "worlds").glob("*"))      # nothing was written


# =============================================================================================================== review M1: regression (B) in three layers
def _ref_from(run, rec, extra_nees=None):
    """A fake stored cell built from a run, in the format of r2_regress_ref.json (None for nan)."""
    cols = list(r2.FORK_COLS_R2); fa = run["fork_arr"]; names = [f"{p}{T}" for p in ("err", "nees", "cov") for T in c2.KEEP_T]
    ref = dict(n_upd=rec["stats"]["n_upd"], n_rej=rec["stats"]["n_rej"], nis_mean_init=rec["stats_win"]["init"]["nis_mean"], nis_mean_bias=rec["stats_win"]["bias"]["nis_mean"], rv=rec["rv"],
               cov={str(k): v for k, v in rec["cov"].items()}, cov_eff={str(k): v for k, v in rec["cov_eff"].items()}, nfork=rec["nfork"],
               cols={n: [None if not np.isfinite(v) else float(v) for v in fa[:, cols.index(n)]] for n in names})
    return ref


def test_compare_B_three_layers(prep_new):
    runner = _script("r2_run"); run = r2.run_filter_r2(prep_new, 1.0, **KW); rec = c2.cell_record(prep_new, "cal", 1.0, run); fa = run["fork_arr"]
    ref = _ref_from(run, rec)
    r = runner.compare_B(rec, fa, ref); assert r["bad"] == [] and r["n_fields"] > 100 and r["guard_min"] > 1e-4                     # identical values pass; the synthetic run's NEES is far from 5.991
    # fork layer: |a-b| <= 1e-6|b| + 1e-12
    cols = list(r2.FORK_COLS_R2)

    def with_cols(delta=None, col="err5"):
        c = {k: list(v) for k, v in ref["cols"].items()}
        c[col] = [v * (1 + delta) if v is not None else None for v in c[col]]
        return dict(ref, cols=c)
    assert runner.compare_B(rec, fa, with_cols(5e-7))["bad"] == [] and runner.compare_B(rec, fa, with_cols(5e-7, "nees10"))["bad"] == []   # inside the fork tolerance (above the old 1e-9)
    r = runner.compare_B(rec, fa, with_cols(5e-6)); assert r["bad_fork"] and not r["bad_exact"] and not r["bad_tight"]
    # tight layer: nis_mean and rv relative 1e-9
    assert runner.compare_B(rec, fa, dict(ref, nis_mean_init=ref["nis_mean_init"] * (1 + 5e-10)))["bad"] == []
    r = runner.compare_B(rec, fa, dict(ref, nis_mean_init=ref["nis_mean_init"] * (1 + 2e-9))); assert r["bad_tight"] and not r["bad_fork"]
    assert runner.compare_B(rec, fa, dict(ref, rv=ref["rv"] * (1 + 2e-9)))["bad_tight"]
    # exact layer: counts and coverage
    assert runner.compare_B(rec, fa, dict(ref, n_upd=ref["n_upd"] + 1))["bad_exact"] and runner.compare_B(rec, fa, dict(ref, nfork=ref["nfork"] + 1))["bad_exact"]
    cv = {k: dict(v) for k, v in (("cov", ref["cov"]),)}; cv["cov"]["10"] = 1.0 - cv["cov"]["10"] if not np.isnan(cv["cov"]["10"]) else 0.0
    assert runner.compare_B(rec, fa, dict(ref, cov=cv["cov"]))["bad_exact"]
    c = {k: list(v) for k, v in ref["cols"].items()}; c["cov10"][0] = 1.0 - c["cov10"][0]
    assert runner.compare_B(rec, fa, dict(ref, cols=c))["bad_exact"]
    # guard: a stored NEES within 100 * 1e-6 (relative) of the coverage bound makes the column fail even though the values agree
    c = {k: list(v) for k, v in ref["cols"].items()}; c["nees10"][0] = c2.C95 * (1 + 3e-5)
    fa2 = fa.copy(); fa2[0, cols.index("nees10")] = c["nees10"][0]
    r = runner.compare_B(rec, fa2, dict(ref, cols=c)); assert r["bad_fork"] and any("coverage bound" in b for b in r["bad_fork"])
    c["nees10"][0] = c2.C95 * (1 + 3e-4); fa2[0, cols.index("nees10")] = c["nees10"][0]
    assert not any("coverage bound" in b for b in runner.compare_B(rec, fa2, dict(ref, cols=c))["bad_fork"])


# =============================================================================================================== review M2: resume only under the same identity
def _write_one(runner, tr, out, ident, drv="2020-01-01-US-X-1", seed=7001):
    res = runner.process_world(drv, seed, "smoke", pool=_pool(), rcal=RCAL, t_off=0.0, truth=tr, ph="Pixel4", plan=[(c2.fault(), ["cal"])], mount="portrait", **KW)
    runner.write_world(out, drv, seed, "smoke", res, ident); return f"{drv}_s{seed}"


def test_resume_requires_same_manifest_versions_and_files(tr, tmp_path):
    runner = _script("r2_run")
    ident = dict(runner.make_ident("smoke", "A" * 64, 1500.0, "POOL"))
    tag = _write_one(runner, tr, tmp_path, ident)
    assert runner.world_state(tmp_path, tag, ident) == ("done", "") and runner.is_done(tmp_path, tag, ident) and runner.is_done(tmp_path, tag)
    assert runner.world_state(tmp_path, "nope_s1", ident) == ("absent", "")
    for key, val in (("manifest_sha", "B" * 64), ("numpy", "0.0.0"), ("scipy", "0.0.0"), ("python", "2.7.18"), ("tend", 600.0), ("pool_digest", "OTHER"), ("rtable_sha256", "x"), ("toff_sha256", "x"), ("mode", "baseline")):
        st, why = runner.world_state(tmp_path, tag, dict(ident, **{key: val}))
        assert st == "stale" and key in why and not runner.is_done(tmp_path, tag, dict(ident, **{key: val})), key
    # files: a damaged file of the same size is detected through the recorded sha256; a missing file too
    W = tmp_path / "worlds"; f = W / f"{tag}.jsonl"; raw = f.read_bytes()
    f.write_bytes(raw[:-3] + b"xx\n"[:3]); assert f.stat().st_size == len(raw)
    assert runner.world_state(tmp_path, tag, ident)[0] == "stale" and runner.world_state(tmp_path, tag)[0] == "stale"
    f.write_bytes(raw); assert runner.world_state(tmp_path, tag, ident)[0] == "done"
    (W / f"{tag}.forks.npz").unlink(); assert runner.world_state(tmp_path, tag, ident)[0] == "stale"
    (W / f"{tag}.done").write_text("{not json"); assert runner.world_state(tmp_path, tag, ident)[0] == "stale"


@real_data
def test_main_refuses_to_skip_or_overwrite_a_world_of_another_manifest(tr, tmp_path):
    runner = _script("r2_run"); drv = c2.list_drives()[0]; out = tmp_path / "o"
    old = dict(runner.make_ident("smoke", "A" * 64, 1500.0, "POOL"))                                 # a world finished under another identity (manifest sha / pool digest)
    tag = _write_one(runner, tr, out, old, drv=drv, seed=5001)
    before = {p.name: p.read_bytes() for p in (out / "worlds").iterdir()}
    with pytest.raises(SystemExit) as e:
        runner.main(["--mode", "smoke", "--out", str(out), "--seeds", "5001", "--drives", "0"])
    assert "REFUSED" in str(e.value) and tag in str(e.value) and "manifest_sha" in str(e.value)
    assert {p.name: p.read_bytes() for p in (out / "worlds").iterdir()} == before                  # nothing skipped, nothing overwritten
    assert runner.main(["--mode", "smoke", "--out", str(out), "--seeds", "5001", "--drives", "0", "--status"]) == 2   # --status reports it and signals


# =============================================================================================================== review O2: per-shard lock
def test_shard_lock(tmp_path):
    runner = _script("r2_run"); logs = []
    p = runner.acquire_lock(tmp_path, 1, 10, log=logs.append)
    d = json.load(open(p)); assert d["pid"] == os.getpid() and d["started"] and p.name == "lock_1_10"
    with pytest.raises(runner.LockError):                                                           # the same shard started twice
        runner.acquire_lock(tmp_path, 1, 10)
    with pytest.raises(runner.LockError):                                                           # a held lock of another shard count in the same directory
        runner.acquire_lock(tmp_path, 0, 3)
    q = runner.acquire_lock(tmp_path, 2, 10); assert q.name == "lock_2_10"                           # another shard of the same count is fine
    runner.release_lock(q); runner.release_lock(p); assert not list(tmp_path.glob("lock_*"))
    # lock files nobody holds are stale whatever they contain (dead pid, reused pid, garbage, EMPTY): taken over; the holder's content is replaced
    for content in (json.dumps(dict(pid=999999, start_ticks=1, started="x")), json.dumps(dict(pid=os.getpid(), start_ticks=12345, started="x")), "garbage", ""):
        (tmp_path / "lock_3_10").write_text(content); logs.clear()
        p = runner.acquire_lock(tmp_path, 3, 10, log=logs.append); assert json.load(open(p))["pid"] == os.getpid() and (bool(logs) == bool(content)); runner.release_lock(p)
    # a lock held by a live process in ANOTHER process is refused; the kernel releases it when that process dies (no pid bookkeeping)
    code = textwrap.dedent(f"""
        import sys, time
        sys.path.insert(0, {str(ROOT / "scripts")!r}); sys.path.insert(0, {str(ROOT / "src")!r})
        import r2_run
        r2_run.acquire_lock({str(tmp_path)!r}, 3, 10); print("held", flush=True); time.sleep(60)
    """)
    live = subprocess.Popen([sys.executable, "-I", "-c", code], stdout=subprocess.PIPE, text=True)
    try:
        assert live.stdout.readline().strip() == "held"
        with pytest.raises(runner.LockError) as e:
            runner.acquire_lock(tmp_path, 3, 10)
        assert str(live.pid) in str(e.value)
        with pytest.raises(runner.LockError):
            runner.acquire_lock(tmp_path, 0, 4)                                                    # another shard count while a live lock exists
    finally:
        live.kill(); live.wait()
    p = runner.acquire_lock(tmp_path, 3, 10, log=logs.append); assert json.load(open(p))["pid"] == os.getpid() and any("stale" in m for m in logs); runner.release_lock(p)
    # two processes starting at the same moment: exactly one gets the lock (the loser never deletes the winner's file)
    code2 = textwrap.dedent(f"""
        import sys, time
        sys.path.insert(0, {str(ROOT / "scripts")!r}); sys.path.insert(0, {str(ROOT / "src")!r})
        import r2_run
        t0 = float(sys.argv[1])
        while time.time() < t0: pass
        try:
            r2_run.acquire_lock({str(tmp_path)!r}, 5, 10); print("won", flush=True); time.sleep(3)
        except r2_run.LockError:
            print("lost", flush=True)
    """)
    t0 = __import__("time").time() + 2.0
    ps = [subprocess.Popen([sys.executable, "-I", "-c", code2, str(t0)], stdout=subprocess.PIPE, text=True) for _ in range(4)]
    outs = [x.communicate()[0].strip() for x in ps]
    assert sorted(outs) == ["lost", "lost", "lost", "won"], outs


# =============================================================================================================== review O4: result-changing parameters, seed list
def test_formal_baseline_refuse_result_changing_parameters(tmp_path):
    runner = _script("r2_run"); out = str(tmp_path / "o")
    for extra in (["--tend", "600"], ["--rtable", str(tmp_path / "R.csv")], ["--resid-dir", str(tmp_path)], ["--raw", str(tmp_path)], ["--derived", str(tmp_path)], ["--drives", "0"]):
        for mode in ("formal", "baseline"):
            with pytest.raises(SystemExit) as e:
                runner.main(["--mode", mode, "--out", out, "--manifest-sha", "0" * 64, *extra])
            assert "REFUSED" in str(e.value) and "not allowed" in str(e.value), (mode, extra)
    assert not (tmp_path / "o").exists()
    # the seed list of a mode is recorded by the first invocation; another shard with a different list is refused
    assert runner.check_run_config(tmp_path, "formal", [3003, 3004]) == [] and runner.check_run_config(tmp_path, "formal", [3004, 3003]) == []
    assert runner.check_run_config(tmp_path, "formal", [3003]) and runner.check_run_config(tmp_path, "baseline", [3009]) == []


# =============================================================================================================== review O1: every column of the series against an independent recomputation
def _spy_run(prep, **kw):
    log = []

    class Spy(EKF):
        def update(s, z, H, Rm):
            e = dict(H=H.copy(), P=s.P.copy(), p0=s.p.copy(), v0=s.v.copy(), ba0=s.ba.copy(), bg0=s.bg.copy(), z=z.copy())
            super().update(z, H, Rm)
            e.update(p1=s.p.copy(), v1=s.v.copy()); log.append(e)
    with mock.patch.object(r2, "EKF", Spy):
        run = r2.run_filter_r2(prep, 1.0, keep64=True, forks=False, series=True, **kw)
    return run, log


def expected_series(prep, run, log, rv=1.0):
    """All 32 columns recomputed from the filter states the spy captured (before / after every update), with no use of r2's recording code.  Row i of an epoch with status > 0 consumes two log
    entries (position update, velocity update), a gated-out epoch one (velocity update only)."""
    w = prep["w"]; Hp = np.zeros((3, 15)); Hp[:, 0:3] = np.eye(3); Hv = np.zeros((2, 15)); Hv[:, 3:5] = np.eye(2)
    Rp = np.diag(w.rcal["pos"]) * rv; Rv = np.diag(w.rcal["vel"]) * rv
    s, ci = run["series"]["s"], run["series"]["ci"]; E = np.full((len(s), len(r2.SERIES_COLS)), np.nan); ix = {c: i for i, c in enumerate(r2.SERIES_COLS)}; j = 0
    for i in range(len(s)):
        if s[i] > 0:
            a, b = log[j], log[j + 1]; j += 2; assert a["H"].shape[0] == 3 and b["H"].shape[0] == 2
        else:
            a = b = log[j]; j += 1; assert b["H"].shape[0] == 2
        c = ci[i]; Pc, Vm = prep["Pc"][c], prep["Vm"][c]
        z = Pc - a["p0"]; S = Hp @ a["P"] @ Hp.T + Rp
        zv = Vm - (a["v1"][:2] if s[i] > 0 else a["v0"][:2]); Sv = Hv @ b["P"] @ Hv.T + Rv
        row = dict(nis_pos=z[:2] @ np.linalg.solve(S[:2, :2], z[:2]), nis_vel=zv @ np.linalg.solve(Sv, zv), nu_E=z[0], nu_N=z[1], nu_U=z[2], S_EE=S[0, 0], S_NN=S[1, 1], S_EN=S[0, 1], S_UU=S[2, 2],
                   nuv_E=zv[0], nuv_N=zv[1], Sv_EE=Sv[0, 0], Sv_NN=Sv[1, 1], Sv_EN=Sv[0, 1],
                   rvel_E=(Vm - b["v1"][:2])[0], rvel_N=(Vm - b["v1"][:2])[1], ep_E=(a["p0"][:2] - w.pc[c, :2])[0], ep_N=(a["p0"][:2] - w.pc[c, :2])[1],
                   shift_E=prep["shift"][c, 0], shift_N=prep["shift"][c, 1], vf_E=a["v0"][0], vf_N=a["v0"][1], ba_x=a["ba0"][0], ba_y=a["ba0"][1], ba_z=a["ba0"][2],
                   bg_x=a["bg0"][0], bg_y=a["bg0"][1], bg_z=a["bg0"][2], chib=a["ba0"] @ np.linalg.solve(a["P"][9:12, 9:12], a["ba0"]) + a["bg0"] @ np.linalg.solve(a["P"][12:15, 12:15], a["bg0"]))
        if s[i] > 0:
            rp = Pc - b["p1"]; row.update(rpos_E=rp[0], rpos_N=rp[1], rpos_U=rp[2])
        for k, v in row.items():
            E[i, ix[k]] = v
    assert j == len(log)
    return E


def bad_columns(X, E):
    return [c for i, c in enumerate(r2.SERIES_COLS) if not np.allclose(X[:, i], E[:, i], rtol=1e-12, atol=1e-300, equal_nan=True)]


def test_every_series_column_against_independent_recomputation(prep_new, monkeypatch):
    for gate_small in (False, True):                                                                 # second pass: almost every update gated out -> status 0 and 2 rows
        if gate_small:
            monkeypatch.setattr(c2, "GATE_NIS", 0.02)
        run, log = _spy_run(prep_new, **KW); X = run["x64"]; E = expected_series(prep_new, run, log)
        assert bad_columns(X, E) == []
        for i, c in enumerate(r2.SERIES_COLS):                                                      # every column is a real test: finite values and not constant (except the all-zero shift)
            col = X[:, i]; assert np.isfinite(col).any(), c
            if c not in ("shift_E", "shift_N"):
                assert np.nanstd(col) > 0, c
        if gate_small:
            assert {0, 2} <= set(np.unique(run["series"]["s"]))
        # mutations the check must catch (review: moving rpos / rvel before the velocity update, swapping columns)
        ix = {c: i for i, c in enumerate(r2.SERIES_COLS)}; s = run["series"]["s"]; ci = run["series"]["ci"]
        M = X.copy(); M[:, [ix["rpos_E"], ix["rvel_E"]]] = M[:, [ix["rvel_E"], ix["rpos_E"]]]; assert bad_columns(M, E)
        M = X.copy(); M[:, [ix["nuv_E"], ix["rvel_E"]]] = M[:, [ix["rvel_E"], ix["nuv_E"]]]; assert set(bad_columns(M, E)) == {"nuv_E", "rvel_E"}
        M = X.copy(); M[:, [ix["ba_x"], ix["bg_x"]]] = M[:, [ix["bg_x"], ix["ba_x"]]]; assert set(bad_columns(M, E)) == {"ba_x", "bg_x"}
        M = X.copy(); M[:, [ix["Sv_EE"], ix["Sv_NN"]]] = M[:, [ix["Sv_NN"], ix["Sv_EE"]]]; assert set(bad_columns(M, E)) == {"Sv_EE", "Sv_NN"}
        M = X.copy(); j = 0                                                                         # timing: residuals taken after the position update only (before the velocity update)
        for i in range(len(s)):
            if s[i] > 0:
                a = log[j]; j += 2
                M[i, ix["rvel_E"]] = prep_new["Vm"][ci[i]][0] - a["v1"][0]; M[i, ix["rpos_E"]] = prep_new["Pc"][ci[i]][0] - a["p1"][0]
            else:
                j += 1
        assert {"rpos_E", "rvel_E"} <= set(bad_columns(M, E))
        M = X.copy(); M[1:, [ix["ba_x"], ix["bg_x"], ix["vf_E"], ix["ep_E"]]] = X[:-1, [ix["ba_x"], ix["bg_x"], ix["vf_E"], ix["ep_E"]]]     # recorded one epoch late
        assert {"ba_x", "bg_x", "vf_E", "ep_E"} <= set(bad_columns(M, E))


# =============================================================================================================== rho column (design s5.8 item 2; analysis-side interface)
def _rho_from_series(X, den, s, t, t0):
    ix = {c: i for i, c in enumerate(r2.SERIES_COLS)}
    return float(np.median(((X[:, ix["S_EE"]] + X[:, ix["S_NN"]] - den) / den)[(s == 1) & (t >= t0)]))


@pytest.mark.parametrize("rv,gate_small", [(1.0, False), (0.55, False), (1.0, True)])
def test_rho_in_record_matches_rho_recomputed_from_series(prep_new, rv, gate_small, monkeypatch):
    """`rho` of a cell record = {init, bias}: median over the accepted (status 1; status 2 and 0 never count) updates of the statistics window of tr(HPH')_EN / trRp_EN, where the record's `trRp_EN`
    = Rp[0,0] + Rp[1,1] (R_p already multiplied by rv; the denominator).  Recomputed from the series as (S_EE + S_NN - trRp_EN) / trRp_EN: float64 columns agree to 1e-9 (cancellation S - R_p),
    the stored float32 columns to 1e-5 (float32 rounding 6e-8 of S ~ 3.7 m^2 against tr(HPH') ~ 0.3 m^2 gives up to ~1e-6 per update).  The gate-small case has status 2 updates."""
    if gate_small:
        monkeypatch.setattr(c2, "GATE_NIS", 0.02)
    run = r2.run_filter_r2(prep_new, rv, keep64=True, **KW); rec = c2.cell_record(prep_new, "cal", rv, run, dict(rho=run["rho"], trRp_EN=run["trRp_EN"]))
    s, t = run["series"]["s"], run["series"]["t"]; den = rec["trRp_EN"]
    assert den == float(prep_new["w"].rcal["pos"][0] * rv + prep_new["w"].rcal["pos"][1] * rv) or np.isclose(den, rv * (RCAL["pos"][0] + RCAL["pos"][1]), rtol=1e-15)
    if gate_small:
        assert 2 in set(np.unique(s)) and (s == 1).sum() >= 1
    for X, tol in ((run["x64"], 1e-9), (run["series"]["x"].astype(np.float64), 1e-5)):
        for name, t0 in (("init", run["t_stat0"]), ("bias", run["t_eff0"])):
            if ((s == 1) & (t >= t0)).any():
                assert np.isclose(_rho_from_series(X, den, s, t, t0), rec["rho"][name], rtol=tol, atol=0), (name, tol)
            else:
                assert np.isnan(rec["rho"][name])
    if not gate_small:
        assert 0.0 < rec["rho"]["init"] < 1.0
    # the value is carried by run_world_r2 into the jsonl record and is not part of the old-mode comparison keys
    out = r2.run_world_r2(DRV, "Pixel4", 3, [(c2.fault(), ["cal"])], pool=_pool(), rcal=RCAL, truth=_truth(), mount="portrait", mode="old", **KW)
    r = out["cells"][0]; assert set(r["rho"]) == {"init", "bias"} and np.isfinite(r["rho"]["init"]) and np.isclose(r["trRp_EN"], RCAL["pos"][0] + RCAL["pos"][1], rtol=1e-15)
    assert "rho" not in _script("r2_run").A_KEYS and "trRp_EN" not in _script("r2_run").A_KEYS
    json.dumps(r["rho"])


@pytest.mark.skipif(not (ROOT / "runs/r_est_20261024/R_table.csv").exists(), reason="R table not present")
@pytest.mark.parametrize("rv", [1.0, 0.55])
def test_rho_with_the_real_R_table_matches_recomputation_from_trRp_EN(tr, rv):
    """Review round 2 N1: with the REAL R table (non-integer variances: 1.6438 + 1.7364 = 3.38019, not 3.381) the rho of the record and the rho recomputed from the series with the record's `trRp_EN`
    agree to 1e-5 (float32 series), while the rounded constant 3.381 would be off by ~3e-3 (the analysis side must read `trRp_EN`)."""
    rcal = c2.load_R(str(ROOT / "runs/r_est_20261024/R_table.csv")); w = r2.make_world_r2(DRV, "Pixel4", 3, pool=_pool(), rcal=rcal, truth=tr, mount="portrait", mode="new")
    prep = r2.prepare_r2(w, c2.fault()); assert prep["ok"]
    out = r2.run_world_r2(DRV, "Pixel4", 3, [(c2.fault(), ["cal", "rfix"])], pool=_pool(), rcal=rcal, truth=tr, mount="portrait", mode="new", **KW)
    for rec in out["cells"]:
        ser = out["series"][rec["series_key"]]; X = ser["x"].astype(np.float64); den = rec["trRp_EN"]
        assert np.isclose(den, rec["rv"] * (rcal["pos"][0] + rcal["pos"][1]), rtol=1e-15) and abs(den / rec["rv"] - 3.381) > 5e-4
        for name, t0 in (("init", rec["t_stat0"]), ("bias", rec["t_eff0"])):
            assert np.isclose(_rho_from_series(X, den, ser["s"], ser["t"], t0), rec["rho"][name], rtol=1e-5, atol=0), name
            rounded = _rho_from_series(X, rec["rv"] * 3.381, ser["s"], ser["t"], t0)
            assert abs(rounded - rec["rho"][name]) / rec["rho"][name] > 1e-3                       # the old, hard-coded constant fails the 1e-5 check by orders of magnitude


def test_freeze_file_list_contains_the_analysis_inputs_and_has_no_duplicates():
    runner = _script("r2_run"); frz = runner.FRZ
    for f in ("runs/c2_formal_20261025/merged/results_formal.jsonl", "runs/c2_formal_20261025/merged/results_base.jsonl", "runs/c2_velnis_20261031/out/results.jsonl",
              "research/phase3/stage6/R2_OUTPUT_SCHEMA.md", "runs/c2_supp_20261030/toff.json", "runs/r_est_20261024/R_table.csv", "research/phase3/stage6/R2_DESIGN.md"):
        assert f in frz.FILES, f
    assert len(frz.FILES) == len(set(frz.FILES))
    missing = [f for f in frz.FILES if not (ROOT / f).exists()]
    assert not missing, missing
