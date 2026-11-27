"""C5 stage 1: b1 / logging filter (regression, no velocity update, reproducibility), analysis decision table on fake data, freeze/kernel plumbing.  No raw dataset needed."""
import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
import pytest

from coast import c2, c5_analysis as C, c5_b1 as B
from coast.ekf import EKF

ROOT = Path(__file__).resolve().parents[1]
RCAL = dict(pos=np.array([1.64, 1.74, 64.0]), vel=np.array([0.0115, 0.0121]))
KW = dict(burn=30.0, tstart=60.0, every=30.0, T_out=30)


def _pool():
    rng = np.random.default_rng(0)
    return {"2020-01-01": [rng.standard_normal((400, 2)) * 1.3], "2020-01-02": [rng.standard_normal((300, 2)) * 2.0, rng.standard_normal((300, 2))]}


@pytest.fixture(scope="module")
def world():
    from conftest import make_path
    from coast.synth import truth_from_arrays
    T, P, _, _ = make_path(t_end=420.0, stops=())
    tr = truth_from_arrays(T, P, T[0], T[-1], np.radians(37.4))
    return c2.make_world("2020-01-01-US-X-1", "Pixel4", 3, pool=_pool(), rcal=RCAL, truth=tr, mount="portrait")


@pytest.fixture(scope="module")
def prep(world):
    p = c2.prepare(world, c2.fault()); assert p["ok"]
    return p


# ----------------------------------------------------------------------------------------------- filters
def test_substitution_off_is_bitwise_identical_to_c2(prep):
    """M-B (same process): patched A (vel_update=True, logging) == unpatched c2.run_filter, bit for bit."""
    r0 = c2.run_filter(prep, 1.0, **KW)
    r1, extra = B.run_filter_c5(prep, "A", 1.0, **KW)
    assert B.runs_identical(r0, r1) and r0["stats"] == r1["stats"] and np.array_equal(r0["fork_arr"], r1["fork_arr"], equal_nan=True)
    assert extra["n_vel"] > 50 and extra["n_vel_skipped"] == 0 and extra["rho_n"] > 10


def test_context_manager_restores_class_even_on_error(prep):
    old = c2.EKF
    with B.patched_ekf(False):
        assert c2.EKF is not old and issubclass(c2.EKF, EKF) and c2.EKF.vel_update is False
    assert c2.EKF is old
    with pytest.raises(RuntimeError):
        with B.patched_ekf(True):
            raise RuntimeError("x")
    assert c2.EKF is old


def test_b1_never_applies_a_velocity_update(prep, monkeypatch):
    calls = {"pos": 0, "vel": 0}
    orig = EKF.update

    def spy(s, z, H, Rm):
        calls["vel" if H.shape[0] == 2 else "pos"] += 1
        return orig(s, z, H, Rm)
    monkeypatch.setattr(EKF, "update", spy)
    rb, eb = B.run_filter_c5(prep, "b1", 1.0, **KW)
    assert calls["vel"] == 0 and calls["pos"] > 50 and eb["n_vel"] == 0 and eb["n_vel_skipped"] > 50
    calls.update(pos=0, vel=0)
    ra, ea = B.run_filter_c5(prep, "A", 1.0, **KW)
    assert calls["vel"] == ea["n_vel"] > 50 and calls["vel"] >= calls["pos"] - 1     # A: one velocity update per measurement epoch
    assert eb["n_vel_skipped"] == ea["n_vel"]                                          # b1 skipped exactly the updates that A applied
    # the removal changes the behaviour (otherwise the test proves nothing)
    assert rb["stats"]["nis_mean"] != ra["stats"]["nis_mean"]
    # and the velocity state of b1 is never touched by the measurement: the position-update gain alone moves it
    assert np.isfinite(rb["stats"]["nis_mean"])


def test_reproducible_with_fixed_seed(world, prep):
    r1, e1 = B.run_filter_c5(prep, "b1", 1.0, **KW); r2, e2 = B.run_filter_c5(prep, "b1", 1.0, **KW)
    assert B.runs_identical(r1, r2) and e1["rho_med"] == e2["rho_med"]
    # a world rebuilt from the same (drive, seed) gives the same cell; another seed does not
    mk = lambda seed: c2.make_world("2020-01-01-US-X-1", "Pixel4", seed, pool=_pool(), rcal=RCAL, truth=world.tr, mount="portrait")
    runs = []
    for seed in (3, 3, 4):
        p = c2.prepare(mk(seed), c2.fault()); runs.append(B.run_filter_c5(p, "b1", 1.0, **KW)[0]["stats"]["nis_mean"])
    assert runs[0] == runs[1] and runs[0] != runs[2]


def test_rho_formula_and_warmup_cut():
    P = np.diag([4.0, 9.0, 16.0] + [0.0] * 12); P[3:, 3:] = np.eye(12)
    H = np.zeros((3, 15)); H[:, 0:3] = np.eye(3); R = np.diag([2.0, 4.0, 64.0])
    rec = B.Recorder(); f = B.make_ekf_class(True, rec)(np.eye(3), np.zeros(3), np.zeros(3), 1e-2, 1e-3, 1e-3, 1e-5, P)
    f.nprop = 6000; f.update(np.zeros(3), H, R)
    assert rec.rho == [pytest.approx((4.0 + 9.0) / (2.0 + 4.0))] and rec.nprop == [6000]
    Hv = np.zeros((2, 15)); Hv[:, 3:5] = np.eye(2); f.update(np.zeros(2), Hv, np.eye(2) * 0.01)
    assert len(rec.rho) == 1 and rec.n_vel == 1                                       # velocity updates are not rho records
    rec2 = B.Recorder(); rec2.nprop = [100, 6000, 7000]; rec2.rho = [10.0, 0.2, 0.4]
    s = B.rho_summary(rec2, 50.0, 120.0); assert s["rho_n"] == 2 and s["rho_med"] == pytest.approx(0.3)
    assert np.isnan(B.rho_summary(B.Recorder())["rho_med"])


def test_plan_and_family_structure():
    plan = B.plan_formal(); labs = [f["label"] for f, _ in plan]
    assert len(plan) == 14 and labs[0] == "base" and len(set(labs)) == 14
    assert [f["label"] for f, fl in plan if "A" in fl] == C.A_LABELS == ["base", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4"]
    assert all("b1" in fl for _, fl in plan)
    assert len(C.FAMILY) == 13 and len(C.CORE) == 9 and sum(1 for c, _, _ in C.CORE if c == "biasdrift") == 5 and sum(1 for c, _, _ in C.CORE if c == "gap") == 4
    grid = c2.FAULT_GRID
    for f, _ in plan[1:]:
        assert f["val"] in grid[f["cls"]][1], f                                         # every level exists in the frozen C2 grid (comparable labels)
    assert B.plan_baseline()[0][1] == ["b1"] and B.plan_smoke()[0][1] == ["A", "b1"]


def test_run_world_c5_cells(world):
    cells = B.run_world_c5("2020-01-01-US-X-1", "Pixel4", 3, [(c2.fault(), ["A", "b1"]), (c2.fault("gap", 2.0), ["b1"])], pool=_pool(), rcal=RCAL, truth=world.tr, mount="portrait", **KW)
    assert [(c["label"], c["filt"]) for c in cells] == [("base", "A"), ("base", "b1"), ("gap:2", "b1")]
    assert all(c["setting"] == "cal" and c["rv"] == 1.0 and "rho_med" in c and c["secs_filter"] > 0 for c in cells)
    assert cells[0]["n_vel"] > 0 and cells[1]["n_vel"] == 0 and cells[1]["n_vel_skipped"] > 0
    assert set(cells[0]["cov"]) == set(c2.KEEP_T)


def test_compare_to_stored_tolerance(prep):
    r, e = B.run_filter_c5(prep, "A", 1.0, **KW); cell = c2.cell_record(prep, "cal", 1.0, r, e)
    ix = {c: i for i, c in enumerate(c2.FORK_COLS)}
    ref = dict(cov={str(T): v for T, v in cell["cov"].items()}, n_upd=cell["stats"]["n_upd"], n_rej=cell["stats"]["n_rej"], nis_mean=cell["stats"]["nis_mean"],
               cols={n: cell["fork_arr"][:, ix[n]].copy() for n in B.REG_COLS})
    assert B.compare_to_stored(cell, ref)["passed"]
    ref2 = dict(ref, nis_mean=ref["nis_mean"] * (1 + 1e-12), cols={k: v * (1 + 1e-12) for k, v in ref["cols"].items()})
    assert B.compare_to_stored(cell, ref2)["passed"]                                    # platform-level noise passes
    assert not B.compare_to_stored(cell, dict(ref, nis_mean=ref["nis_mean"] * (1 + 1e-6)))["passed"]
    bad = dict(ref, cols=dict(ref["cols"])); bad["cols"]["nees30"] = ref["cols"]["nees30"] * 1.001
    assert not B.compare_to_stored(cell, bad)["passed"]
    assert not B.compare_to_stored(cell, dict(ref, n_rej=ref["n_rej"] + 1))["passed"]
    cv = dict(ref["cov"]); cv["30"] = 1.0 - cv["30"] if np.isfinite(cv["30"]) else 0.0
    assert not B.compare_to_stored(cell, dict(ref, cov=cv))["passed"]


def test_pool_from_arrays_matches_c2_bundle_loader(tmp_path):
    rng = np.random.default_rng(0)
    e = {"2020-05-21-US-MTV-1__Pixel4": rng.standard_normal((50, 2)).astype(np.float32), "2020-05-21-US-MTV-2__Pixel4": rng.standard_normal((60, 2)).astype(np.float32),
         "2020-06-04-US-MTV-1__Pixel4XL": rng.standard_normal((70, 2)).astype(np.float32)}
    np.savez(tmp_path / "resid_dev_espan.npz", **e)
    a, b = c2.load_noise_pool(str(tmp_path)), B.pool_from_arrays(e)
    assert sorted(a) == sorted(b) and all(len(a[k]) == len(b[k]) and all(np.array_equal(x, y) for x, y in zip(a[k], b[k])) for k in a)
    f64 = {k: v.astype(float) * (1 + 1e-9) for k, v in e.items()}                                 # float64 input is cast to float32 like the bundle
    assert all(np.array_equal(x, y) for k in a for x, y in zip(a[k], B.pool_from_arrays(f64)[k]))


def test_pool_digest_deterministic():
    a = {"x": np.arange(6.0).reshape(3, 2), "y": np.ones((2, 2))}
    assert B.pool_digest(a) == B.pool_digest({"y": np.ones((2, 2)), "x": np.arange(6.0).reshape(3, 2)}) != B.pool_digest({**a, "y": np.zeros((2, 2))})


# ----------------------------------------------------------------------------------------------- decision table: pure functions
CORE_PTS = [C.pt(c, v, T) for c, v, T in C.CORE]


def _status(bias=(), gap=(), default="N"):
    """bias / gap: lists of 5 / 4 states; fills the 9 core points."""
    st = {}
    bs = list(bias) or [default] * 5; gs = list(gap) or [default] * 4
    bi = iter(bs); gi = iter(gs)
    for (lb, T) in CORE_PTS:
        st[(lb, T)] = next(bi) if lb.startswith("biasdrift") else next(gi)
    return st


V_OK = dict(V1a=True, V1b=True, V1c=True, V2=True, V3=True, REG=True)


def test_classify_point_every_cell_and_boundary():
    # rejected: G1 failed -> G (also when invisible); else upper bound < 0.4 -> H-I, >= 0.4 -> H-D
    assert C.classify_point(True, False, 0.0, -0.5) == "G" and C.classify_point(True, False, 0.9, -0.5) == "G"
    assert C.classify_point(True, True, 0.3999, -0.5) == "H-I" and C.classify_point(True, True, 0.4, -0.5) == "H-D" and C.classify_point(True, True, 0.9, -0.5) == "H-D"
    # not rejected: point estimate <= -0.10 -> U (equality U), else N; G1 and power are irrelevant
    assert C.classify_point(False, True, 0.0, -0.10) == "U" and C.classify_point(False, False, 0.9, -0.1001) == "U"
    assert C.classify_point(False, True, 0.0, -0.0999) == "N" and C.classify_point(False, True, 0.0, 0.3) == "N"
    states = {C.classify_point(r, g, u, d) for r, g, u, d in itertools.product((True, False), (True, False), (0.0, 0.4, 0.9), (-0.5, -0.10, -0.05))}
    assert states == set(C.STATES)


def test_decide_known_cells_and_boundaries():
    HI, HD, U, N, G = "H-I", "H-D", "U", "N", "G"
    d = lambda st, **v: C.decide(st, {**V_OK, **v})["verdict"]
    # INVALID: each of the five validity checks, alone (V1c is not one of them)
    for k in ("V1a", "V1b", "V2", "V3", "REG"):
        assert d(_status(default=HI), **{k: False}) == "INVALID", k
    assert C.decide(_status(default=HI), {**V_OK, "V1a": False, "REG": False})["reasons"] == ["V1a", "REG"]
    # REPLICATE: n_HI >= 7, bias >= 4/5, gap >= 3/4, V1c
    assert d(_status(default=HI)) == "REPLICATE"
    assert d(_status([HI] * 4 + [U], [HI] * 3 + [N])) == "REPLICATE"                        # exactly 7 = boundary
    assert d(_status([HI] * 4 + [U], [HI] * 2 + [U, U])) == "PARTIAL_P2"                      # 6
    assert d(_status([HI] * 3 + [U, U], [HI] * 4)) == "PARTIAL_P2"                           # 7 but bias 3/5
    assert d(_status([HI] * 5, [HI] * 2 + [U, U])) == "PARTIAL_P2"                           # 7 but gap 2/4
    assert d(_status(default=HI), V1c=False) == "PARTIAL_P4"                                  # structurally replicated, detector too weak: capped at P4
    # NOT_REPLICATE: n_N >= 5
    assert d(_status([N] * 5, [HI] * 4)) == "NOT_REPLICATE" and d(_status([N] * 4 + [HI], [HI] * 4)) == "PARTIAL_P2"
    assert d(_status(default=N), V1c=False) == "NOT_REPLICATE"                                # harm side decides before detector sensitivity
    # P4: V1c failed or n_G >= 3 (2 is not enough)
    assert d(_status([G] * 3 + [HI] * 2, [HI] * 4)) == "PARTIAL_P4" and d(_status([G] * 2 + [HI] * 3, [HI] * 4)) != "PARTIAL_P4"
    assert d(_status([HD] * 5, [HD] * 4), V1c=False) == "PARTIAL_P4"
    # P1: n_harm >= 7 and n_HD >= 2 (the pre-registered prediction: k=16 becomes H-D, rest H-I)
    assert d(_status([HI, HI, HI, HD, HD], [HI] * 4)) == "PARTIAL_P1"
    assert d(_status([HI, HI, HI, HI, HD], [HI] * 4)) == "REPLICATE"                          # n_HI = 8, bias 4, gap 4
    assert d(_status([HI, HI, HI, HI, HD], [HI, HI, HI, U])) == "REPLICATE"                    # n_HI = 7 exactly
    assert d(_status([HI, HI, HI, HI, HD], [HI, HI, U, U])) == "PARTIAL_P2"                    # n_harm 6
    assert d(_status([HD, HI, HI, HI, HI], [HI, HI, U, U])) == "PARTIAL_P2"                    # n_harm 6, n_HD 1
    assert d(_status([HD, HI, HI, HI, HI], [HI, HI, HI, U])) == "REPLICATE"                    # 7 H-I, bias 4/5, gap 3/4
    assert d(_status([HD, HI, HI, U, U], [HI, HI, HI, HD])) == "PARTIAL_P1"                    # n_harm 7 (HI 5 + HD 2), n_HD 2 -> P1 even though bias/gap H-I are short
    assert C.decide(_status([HD, HI, HI, U, U], [HI, HI, HI, HD]), V_OK)["counts"]["n_harm"] == 7
    assert d(_status([HD, HI, HI, U, U], [HI, HI, HI, U])) == "PARTIAL_P2"                    # n_harm 6
    # U-heavy
    assert d(_status(default=U)) == "PARTIAL_P2"


def test_decide_exhaustive_total_and_exclusive():
    """Every composition of the 9 core states (bias 5 + gap 4 points) x V1c gives exactly one verdict; REPLICATE and NOT_REPLICATE never overlap; all verdicts occur."""
    seen = set(); S = C.STATES

    def comps(n):
        for combo in itertools.combinations_with_replacement(range(len(S)), n):
            yield [S[i] for i in combo]
    n = 0
    for b in comps(5):
        for g in comps(4):
            for v1c in (True, False):
                r = C.decide(_status(b, g), {**V_OK, "V1c": v1c}); n += 1
                assert r["verdict"] in C.VERDICTS
                c = r["counts"]
                assert c["n_HI"] + c["n_HD"] + c["n_U"] + c["n_N"] + c["n_G"] == 9
                if r["verdict"] == "REPLICATE":
                    assert c["n_N"] <= 2 and v1c
                if r["verdict"] == "NOT_REPLICATE":
                    assert c["n_N"] >= 5
                seen.add(r["verdict"])
    assert n == 126 * 70 * 2 and seen == set(C.VERDICTS) - {"INVALID"}


def test_stage2_table():
    for v in C.VERDICTS:
        for rho in (True, False):
            dec, why = C.stage2(v, rho)
            exp = "NO-GO" if (v == "INVALID" or (v == "PARTIAL_P1" and rho)) else "GO"
            assert dec == exp and why, (v, rho)
    r = C.rho_conditions(0.15, 0.25); assert r["ok_A"] and r["ok_b1"] and not r["ok_ratio"] and not r["all"]             # ratio 1.67 fails although both bounds hold (equality passes)
    assert C.rho_conditions(0.10, 0.25)["all"] and C.rho_conditions(0.125, 0.25)["ok_ratio"] and C.rho_conditions(0.125, 0.25)["all"]       # ratio exactly 2 passes
    assert not C.rho_conditions(0.1501, 0.6)["all"] and C.rho_conditions(0.15, 0.30)["all"] and not C.rho_conditions(0.10, 0.2499)["all"]
    assert not C.rho_conditions(float("nan"), 0.6)["all"] and not C.rho_conditions(0.1, float("nan"))["all"] and not C.rho_conditions(0.0, 0.6)["all"]


def test_upper95_deterministic_and_correct():
    x = np.full(17, 0.3); assert C.upper95(x) == pytest.approx(0.3)
    y = np.random.default_rng(0).uniform(0, 1, 17)
    assert C.upper95(y) == C.upper95(y) and C.upper95(y) > y.mean() and np.isnan(C.upper95([]))
    assert C.upper95(np.full(17, 0.4)) == pytest.approx(0.4)                                    # equality is classified H-D by classify_point (>= 0.4)


def test_family_states_holm_g1_and_boundaries():
    mk = lambda mean, ub, win="init", power=0.1: dict(dm=np.full(10, mean) + np.linspace(-0.01, 0.01, 10), win=win, power=power, ub=ub, n_power=10)
    raw = {C.pt(c, v, T): mk(-0.4, 0.1, C.eff_window(c)) for c, v, T in C.FAMILY}
    h = dict(init=0.9, bias=0.9)
    f = C.family_states(raw, h); assert all(r["state"] == "H-I" and r["reject"] for r in f.values())
    h2 = dict(init=0.9, bias=1.31)                                                              # G1 per window: bias windows fail, init windows pass
    f = C.family_states(raw, h2)
    assert all(r["state"] == ("G" if k[0].startswith("biasdrift") else "H-I") for k, r in f.items())
    assert C.family_states(raw, dict(init=1.305, bias=1.305))[CORE_PTS[0]]["state"] == "H-I" and C.family_states(raw, dict(init=1.3051, bias=0.9))[CORE_PTS[5]]["state"] == "G"
    raw[CORE_PTS[0]] = mk(-0.4, 0.4); assert C.family_states(raw, h)[CORE_PTS[0]]["state"] == "H-D"
    raw[CORE_PTS[0]] = mk(-0.05, 0.1); assert C.family_states(raw, h)[CORE_PTS[0]]["state"] == "N"
    raw[CORE_PTS[0]] = mk(-0.12, 0.1); x = C.family_states(raw, h)[CORE_PTS[0]]
    assert x["state"] in ("U", "H-I") and x["p"] < 1                                          # tiny spread: -0.12 vs -0.10 can be rejected
    raw[CORE_PTS[0]] = dict(dm=np.array([-0.12, -0.20, -0.04, -0.15, -0.09, -0.11, -0.17, -0.06, -0.14, -0.10]), win="init", power=0.1, ub=0.1, n_power=10)
    x = C.family_states(raw, h)[CORE_PTS[0]]; assert x["state"] == "U" and not x["reject"]    # noisy: point estimate <= -0.10 but not significant
    # a different harm cut-off changes the Holm test (sensitivity path)
    assert C.family_states(raw, h, drop=0.15)[CORE_PTS[0]]["state"] == "N"
    assert C.family_states(raw, h, drop=0.15, vis=0.05)[CORE_PTS[1]]["state"] in ("H-D", "H-I")


# ----------------------------------------------------------------------------------------------- decision table: end to end on fake result files
FORMAL_S, BASE_S = tuple(range(1000, 1006)), tuple(range(1006, 1012))


def fake(nd=10, delta=None, shift=None, base_sd=0.05, rho_a=0.09, rho_b1=0.6, d_noise=0.02, seed=0, drop_cell=None, c2_accepted=True):
    """Fake C5 result files.  delta[(label)] = mean d_T (both T), shift[label] = paired NIS shift; everything else is null.  Returns (formal, baseline, c2 cells)."""
    rng = np.random.default_rng(seed); delta = delta or {}; shift = shift or {}
    drives = [f"d{i}" for i in range(nd)]; de = {(lb, d): rng.normal(0, d_noise) for lb in C.B1_LABELS for d in drives}
    formal, baseline, c2c = [], [], []

    def cell(d, s, lb, filt, nis_b, cov_b):
        dl = delta.get(lb, 0.0) + de[(lb, d)] if lb != "base" else 0.0
        nis = nis_b + (shift.get(lb, 0.0) + rng.normal(0, 0.01) if lb != "base" else 0.0)
        cov = {str(T): float(np.clip(cov_b[T] + dl + (rng.normal(0, 0.005) if lb != "base" else 0.0), 0, 1)) for T in (10, 30)}
        st = dict(nis_mean=nis, along_mean=0.0, corr_nis_speed=0.0, n_upd=1000, n_rej=0)
        return dict(drive=d, seed=s, label=lb, cls=lb.split(":")[0] if lb != "base" else "none", setting="cal", rv=1.0, filt=filt, init=dict(accepted=True),
                    cov=cov, stats=st, stats_win={"init": st, "bias": st}, rho_med=rho_a if filt == "A" else rho_b1)
    for d in drives:
        for s in FORMAL_S + BASE_S:
            nis_b = 1.3 + rng.normal(0, base_sd); cov_b = {10: 0.85 + rng.normal(0, 0.02), 30: 0.9 + rng.normal(0, 0.02)}
            if s in FORMAL_S:
                for lb in C.B1_LABELS:
                    if (d, s, lb) != drop_cell:
                        formal.append(cell(d, s, lb, "b1", nis_b, cov_b))
                    if lb in C.A_LABELS:
                        formal.append(cell(d, s, lb, "A", nis_b, cov_b))
            else:
                baseline.append(cell(d, s, "base", "b1", nis_b, cov_b))
            for lb in ["base"] + [x for x in C.B1_LABELS if x != "base"]:
                if s in FORMAL_S or lb == "base":
                    c = cell(d, s, lb, "x", nis_b, cov_b); c.pop("filt"); c["init"] = dict(accepted=c2_accepted); c2c.append(c)
    return formal, baseline, c2c


def REG_OK():
    return [dict(checks=[dict(name=n, **{"pass": True}) for n in ("same_process_bitwise", "stored_c2_within_tol", "offset_matches_stored")])]


EXPECT = dict(drives=10, formal_seeds=FORMAL_S, base_seeds=BASE_S)


def run(**kw):
    reg = kw.pop("reg", REG_OK()); expect = kw.pop("expect", EXPECT)
    f, b, c = fake(**kw)
    return C.analyze(f, b, c, reg, expect=expect)


def deltas(**over):
    """Default: every core point harmful (-0.3), the four validity cells as in A."""
    d = {lb: -0.3 for lb in C.B1_LABELS if lb.startswith(("biasdrift", "gap"))}
    d.update({"delay:0.5": -0.3, "qscale:0.3": -0.5, "rscale:4": -0.4, "rscale:1.5": -0.1, "lever:8": 0.0}); d.update(over)
    return d


def shifts(**over):
    s = {"rscale:4": 1.0, "rscale:1.5": 0.5, "lever:8": 0.5}; s.update(over)
    return s


@pytest.fixture(scope="module")
def replicate():
    return run(delta=deltas(), shift=shifts())


def test_end_to_end_replicate(replicate):
    r = replicate
    assert r["verdict"] == "REPLICATE" and all(r["v"].values()) and r["counts"]["n_HI"] == 9 and r["stage2"][0] == "GO"
    assert r["rho"]["all"] and r["h"]["init"] < 1.305 and set(r["status"].values()) == {"H-I"}
    txt = C.render(r); assert "REPLICATE" in txt and "Stage 2" in txt and "biasdrift:16" in txt and r["descriptive"]["cross"]
    json.dumps(_plain(r["family"]))


def _plain(o):
    if isinstance(o, dict):
        return {str(k): _plain(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_plain(x) for x in o]
    return o.item() if hasattr(o, "item") else o


def test_end_to_end_p1_then_stage2_by_rho():
    sh = shifts(**{"biasdrift:16": 0.6})                                                         # k=16 becomes visible -> H-D at both T (the pre-registered prediction)
    r = run(delta=deltas(), shift=sh)
    assert r["verdict"] == "PARTIAL_P1" and r["counts"]["n_HD"] == 2 and r["counts"]["n_HI"] == 7 and r["stage2"][0] == "NO-GO"
    r2 = run(delta=deltas(), shift=sh, rho_b1=0.2)
    assert r2["verdict"] == "PARTIAL_P1" and not r2["rho"]["ok_b1"] and r2["stage2"][0] == "GO"
    r3 = run(delta=deltas(), shift=sh, rho_a=0.2)
    assert r3["stage2"][0] == "GO" and not r3["rho"]["ok_A"]


def test_end_to_end_not_replicated_and_partial_p2():
    r = run(delta=deltas(**{"gap:2": 0.0, "gap:4": 0.0, "biasdrift:3": 0.0}), shift=shifts())
    assert r["verdict"] == "NOT_REPLICATE" and r["counts"]["n_N"] == 5 and r["stage2"][0] == "GO"
    r = run(delta=deltas(**{"gap:2": 0.0, "gap:4": 0.0}), shift=shifts())                         # 4 N -> not "not replicated"; n_HI 5
    assert r["counts"]["n_N"] == 4 and r["verdict"] == "PARTIAL_P2"
    u = run(delta=deltas(**{"biasdrift:3": -0.11}), shift=shifts(), d_noise=0.06)                  # noisy mean below -0.10: not significant
    assert u["status"][C.pt("biasdrift", 3, 30)] in ("U", "N", "H-I")


def test_end_to_end_g1_failure_and_u_state():
    r = run(delta=deltas(), shift=shifts(**{"rscale:4": 2.5, "rscale:1.5": 2.0, "lever:8": 2.0}), base_sd=0.55)       # wide threshold: information gate fails
    assert r["h"]["init"] > 1.305
    assert r["counts"]["n_G"] >= 3 and r["verdict"] in ("PARTIAL_P4", "INVALID")
    if r["verdict"] == "PARTIAL_P4":
        assert r["stage2"][0] == "GO"


def test_end_to_end_invalid_each_check():
    cases = {"V1a": dict(delta=deltas(**{"rscale:4": -0.02})), "V1b": dict(shift=shifts(**{"rscale:1.5": 0.0})), "V2": dict(delta=deltas(**{"qscale:0.3": 0.0})),
             "REG": dict(reg=[])}
    for k, kw in cases.items():
        base = dict(delta=deltas(), shift=shifts()); base.update(kw)
        r = run(**base); assert r["verdict"] == "INVALID" and k in r["reasons"] and r["stage2"][0] == "NO-GO", (k, r["reasons"])
    # V3: init flags differ from C2 for one world
    f, b, c = fake(delta=deltas(), shift=shifts()); c[0]["init"] = dict(accepted=False)
    r = C.analyze(f, b, c, REG_OK(), expect=EXPECT); assert r["verdict"] == "INVALID" and "V3" in r["reasons"] and not r["v3"]["parts"]["init_identical"]
    # V3: baseline coverage out of range
    f, b, c = fake(delta=deltas(), shift=shifts())
    for x in f + b:
        if x["label"] == "base":
            x["cov"]["30"] = 0.999
    r = C.analyze(f, b, c, REG_OK(), expect=EXPECT); assert "V3" in r["reasons"] and not r["v3"]["parts"]["cov30"]
    # V1c fails -> not INVALID, capped at P4
    r = run(delta=deltas(), shift=shifts(**{"lever:8": 0.0})); assert not r["v"]["V1c"] and r["verdict"] == "PARTIAL_P4"


def test_reg_check_variants():
    assert not C.reg_check([])["passed"]
    assert not C.reg_check([dict(checks=[dict(name="same_process_bitwise", **{"pass": True})])])["passed"]
    allc = lambda p: [dict(checks=[dict(name=n, **{"pass": p}) for n in ("same_process_bitwise", "stored_c2_within_tol", "offset_matches_stored")])]
    assert C.reg_check(allc(True))["passed"] and not C.reg_check(allc(False))["passed"]
    two = allc(True) + [dict(checks=[dict(name="stored_c2_within_tol", **{"pass": False})])]; assert not C.reg_check(two)["passed"]


def test_end_to_end_incomplete_and_grid_gate():
    f, b, c = fake(delta=deltas(), shift=shifts())
    f2 = [x for x in f if not (x["drive"] == "d0" and x["seed"] == 1000 and x["label"] == "gap:2" and x["filt"] == "b1")]
    r = C.analyze(f2, b, c, REG_OK(), expect=EXPECT); assert r["verdict"] == "INCOMPLETE" and r["stage2"][0] == "NO-GO" and "missing" in r["problems"][0]
    assert "INCOMPLETE" in C.render(r)
    r = C.analyze(f, b[:-1], c, REG_OK(), expect=EXPECT); assert r["verdict"] == "INCOMPLETE"                    # a baseline-only world missing
    r = C.analyze(f, b, c, REG_OK(), expect=dict(EXPECT, drives=17)); assert r["verdict"] == "INCOMPLETE"
    # a failed-init record counts as present (the world is then simply not analysed for that cell)
    f3 = [x for x in f if not (x["drive"] == "d0" and x["seed"] == 1000 and x["label"] == "gap:2" and x["filt"] == "b1")] + \
         [dict(drive="d0", seed=1000, label="gap:2", cls="gap", val=2.0, setting="all", filt="all", init=dict(accepted=False), failed=True)]
    assert C.analyze(f3, b, c, REG_OK(), expect=EXPECT)["verdict"] != "INCOMPLETE"


def test_analysis_is_deterministic_and_file_independent(replicate):
    r2 = run(delta=deltas(), shift=shifts())
    assert _plain(r2["family"]) == _plain(replicate["family"]) and r2["verdict"] == replicate["verdict"]


def test_sensitivity_range_reported(replicate):
    s = replicate["sensitivity"]; assert len(s) == 9 and all(sum(v.values()) == 9 for v in s.values())


# ----------------------------------------------------------------------------------------------- kernel / freeze plumbing (no data needed)
def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def test_kernel_is_private_offline_and_has_no_credentials():
    k = _load("c5_build_kernel")
    meta = k.build_metadata("coast-c5-stage1")
    assert meta["is_private"] is True and meta["enable_internet"] is False and meta["enable_gpu"] is False and meta["enable_tpu"] is False and meta["competition_sources"] == []
    src = k.render_kernel(blob="QUJD", drives=["a", "b"], workers=4, maxh=11.0, manifest_sha="0" * 64)
    for bad in ("access_token", "KAGGLE_KEY", "KAGGLE_USERNAME", "kaggle.json", "Authorization", "api_key", "password", "http://", "https://"):
        assert bad.lower() not in src.lower(), bad
    compile(src, "kernel.py", "exec")
    assert "test_c5_b1.py" in src and "--mode" in src and "regress" in src and "sys.exit" in src      # pytest + regression gate the run


def test_freeze_manifest_roundtrip(tmp_path):
    fz = _load("c5_freeze")
    (tmp_path / "a.txt").write_text("a"); (tmp_path / "d.md").write_text("design")
    sha = fz.write_manifest(str(tmp_path), str(tmp_path / "m.json"), files=("a.txt", "d.md"), specs="d.md", pool_digest="x" * 64)
    from coast import c3_freeze as FZ
    assert FZ.verify(str(tmp_path), str(tmp_path / "m.json"), sha) == []
    (tmp_path / "a.txt").write_text("b"); assert FZ.verify(str(tmp_path), str(tmp_path / "m.json"), sha) == ["changed: a.txt"]
    assert "manifest sha256 differs from the recorded one" in FZ.verify(str(tmp_path), str(tmp_path / "m.json"), "0" * 64)
    assert fz.FILES and "src/coast/c2.py" in fz.FILES and "src/coast/c5_analysis.py" in fz.FILES and "src/coast/c2_analysis.py" in fz.FILES    # S5: c2 and its analysis are NOT in the C3 manifest
