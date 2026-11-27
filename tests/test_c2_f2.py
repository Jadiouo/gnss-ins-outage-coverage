"""Synthetic-data tests of the C2 formal analysis additions (F2 contrast, Spearman, merged false alarm, init-failure counts, cov_eff, report script).
No real data: cells are fabricated with known detectability so the expected answers are known."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from coast import c2_analysis as an
from coast.c2 import FAULT_GRID, KEEP_T

ROOT = Path(__file__).resolve().parents[1]
CAT = {cls: v[0] for cls, v in FAULT_GRID.items()}


def test_fmt_power_zero_is_undetectable():
    assert "不可偵測" in an.fmt_power(0.0)
    assert an.fmt_power(0.25) == "0.25" and an.fmt_power(float("nan")) == "n/a"


def _power(vals_by_class, drives=17):
    return {c: {f"d{i}": v for i in range(drives)} for c, v in vals_by_class.items()}


def test_f2_contrast_recovers_known_difference():
    pw = _power({"delay": 0.0, "lever": 0.1, "biasdrift": 0.8, "gap": 0.6})
    r = an.f2_contrast(pw, CAT, ["delay", "lever", "biasdrift", "gap"])
    assert abs(r["diff"] - (0.05 - 0.7)) < 1e-12 and r["n_drives"] == 17
    assert r["hi"] < 0 and r["lo"] <= r["diff"] <= r["hi"]


def test_f2_not_estimable_when_a_category_is_empty():
    pw = _power({"delay": 0.0, "lever": 0.1})
    r = an.f2_contrast(pw, CAT, ["delay", "lever"])
    assert np.isnan(r["diff"]) and r["visible"] == []


def test_f2_only_uses_selected_classes():
    pw = _power({"delay": 0.0, "biasdrift": 1.0, "gap": 0.0})
    r = an.f2_contrast(pw, CAT, ["delay", "biasdrift"])          # gap not rejected by F1 -> excluded
    assert abs(r["diff"] + 1.0) < 1e-12


def test_spearman_ranking_sign():
    pw = _power({"delay": 0.0, "lever": 0.05, "rscale": 0.5, "qscale": 0.4, "biasdrift": 0.9, "gap": 0.8})
    r = an.spearman_ranking(pw, CAT, list(pw))
    assert r["rho"] > 0.8 and r["n_classes"] == 6
    pw2 = _power({"delay": 0.9, "lever": 0.8, "rscale": 0.5, "qscale": 0.4, "biasdrift": 0.1, "gap": 0.0})
    assert an.spearman_ranking(pw2, CAT, list(pw2))["rho"] < -0.8


def _cell(drive, seed, label, setting="cal", nis=2.0, cov30=0.95, rv=1.0, failed=False, cov_eff=None):
    cls = label.split(":")[0] if label != "base" else "none"
    c = dict(drive=drive, seed=seed, label=label, cls=cls, val=0, setting=setting, rv=rv, donor="2020-05-14", init=dict(accepted=True, yaw_err0=1.0), nfork=50, nfork_eff=40,
             stats=dict(nis_mean=nis, along_mean=0.0, corr_nis_speed=0.0, n_rej=1, n_upd=500), stats_win={"init": dict(nis_mean=nis, along_mean=0.0, corr_nis_speed=0.0),
                                                                                                      "bias": dict(nis_mean=nis, along_mean=0.0, corr_nis_speed=0.0)},
             cov={str(T): cov30 for T in KEEP_T}, cov_eff={str(T): cov_eff if cov_eff is not None else cov30 for T in KEEP_T}, unhealed_rate=0.0)
    if failed:
        return dict(drive=drive, seed=seed, cls=cls, val=0, label=label, setting="all", init=dict(accepted=False, yaw_err0=40.0), failed=True)
    return c


def synth(n_drive=17, seeds=(1000, 1001, 1002, 1003), seed=0):
    """Fault-free NIS ~ N(2, .05); delay: no NIS shift; biasdrift/gap: no shift (undetectable); rscale: NIS +1 (detectable); lever: NIS +0.01.
    Coverage drop 0.3 for every class at T=10,30 so F1 rejects all."""
    rng = np.random.default_rng(seed); cells = []
    tops = {cls: f"{cls}:{v[1][-1]:g}" for cls, v in FAULT_GRID.items()}
    shift = {"rscale": 1.0}
    for d in range(n_drive):
        for s in seeds:
            nb = 2.0 + 0.05 * rng.standard_normal()
            cells.append(_cell(f"d{d:02d}", s, "base", nis=nb, cov30=0.95))
            for cls, lb in tops.items():
                cells.append(_cell(f"d{d:02d}", s, lb, nis=nb + shift.get(cls, 0.0) + 0.001 * rng.standard_normal(), cov30=0.95 - 0.3 + 0.01 * rng.standard_normal(), cov_eff=0.5))
    cells.append(_cell("d00", 1000, "lever:16", failed=True))                 # one init failure
    return cells


def test_pair_false_alarm_merged_and_effective_n():
    cells = [c for c in synth() if c["label"] == "base"]
    thr = an.calibrate_pairs(cells, "cal", win="init")
    fa = an.pair_false_alarm_merged(cells, thr, "cal", win="init")
    assert set(fa["nis"]) == {"one", "two", "n_pairs", "n_runs"}
    assert fa["nis"]["n_runs"] == 17 * 4 and fa["nis"]["n_pairs"] == 17 * 4 * 3        # 4 seeds -> 12 ordered pairs per drive
    assert 0.02 <= fa["nis"]["one"] <= 0.08 and 0.02 <= fa["nis"]["two"] <= 0.08       # in-sample: ~5%


def test_init_failure_counts_and_cov_eff():
    cells = synth()
    fc = an.init_failure_counts(cells)
    assert fc["lever:16"]["n_failed"] == 1 and fc["lever:16"]["n_worlds"] == 17 * 4 and fc["delay:0.5"]["n_failed"] == 0
    ce = an.cov_eff_delta(cells, "rscale:4", "cal", 30); pa = an.paired_delta(cells, "rscale:4", "cal", 30)
    assert abs(np.mean([x for v in ce.values() for x in v]) - (0.5 - 0.95)) < 1e-9
    assert abs(np.mean([x for v in pa.values() for x in v]) - (-0.3)) < 0.02


def test_report_script_end_to_end_on_synthetic_data(tmp_path):
    cells = synth()
    # fault-free baseline-only worlds (extra seeds) as the 4th kernel would provide
    base_only = [c for c in synth(seeds=(1006, 1007, 1008, 1009), seed=5) if c["label"] == "base"]
    for fn, cs in (("f.jsonl", cells), ("b.jsonl", base_only)):
        (tmp_path / fn).write_text("\n".join(json.dumps(c) for c in cs) + "\n")
    out = tmp_path / "report.md"
    r = subprocess.run([sys.executable, str(ROOT / "scripts/c2_analyze.py"), "--formal", str(tmp_path / "f.jsonl"), "--baseline", str(tmp_path / "b.jsonl"), "--out", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    t = out.read_text()
    assert "pilot" not in t.split("\n")[0].lower() and t.startswith("# C2 fault-injection report")
    assert "F2" in t and "Spearman" in t and "cov_eff" in t and "init gate" in t.lower()
    assert "在此門檻下不可偵測" in t                    # delay/lever/biasdrift/gap have power 0 in the synthetic data
    assert "rscale:4" in t and "Holm" in t
