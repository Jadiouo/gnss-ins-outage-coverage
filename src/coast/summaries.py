"""Per-run summaries of Experiment 2: flat table <-> run dicts of the frozen analysis.

One row of the table is one run (one world x one level x one R setting).  The row carries every scalar that the analysis and the post hoc
programs of Experiment 2 read from a run: coverage at eight outage lengths, run-average NIS (position, speed, J), their windows, the
statistic of every sequential check, and the run maxima of the monitor bank.  The per-update series are not part of the table.

Trajectories and noise days are numbers (T01 to T17; noise days 1 to 8).  The numbers keep the sort order of the original names, so
every analysis function that sorts drives or dates gives the same indices as on the original data.

The table itself (data/exp2_run_summaries.csv.gz) is not part of the public repository; it is available from the author on request (data/README.md describes the columns).
"""
import csv
import gzip
import math

COV_T = (1, 2, 5, 10, 20, 30, 45, 60)
WINDOWS = ("init", "bias")
SW_KEYS = ("n_upd", "nis_mean", "nis_med", "along_mean", "corr_nis_speed", "n_rej")
X_KEYS = ("nis", "nisv", "j_en", "j_full", "n", "along", "corr")
MECH_KEYS = ("e2", "nu2", "nn2", "ne", "n")
K_SET = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512)
HEAD = ("trajectory", "seed", "group", "label", "setting", "noise_day", "rv", "failed", "accepted", "trRp_EN", "nfork", "mode", "noise", "phone", "t_off", "gate", "n_epoch")
META_KEYS = ("mode", "noise", "phone", "t_off", "gate", "n_epoch")


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "1" if v else "0"
    if isinstance(v, float):
        return repr(v)
    return str(v)


def _num(s):
    if s == "":
        return None
    return float(s)


def flatten(r, bank=None):
    """Run dict (frozen reader format, plus r['det'] if filled) -> ordered dict of column name -> value."""
    o = {}
    o["trajectory"], o["seed"], o["label"], o["setting"] = r["drive"], r["seed"], r["label"], r["setting"]
    o["noise_day"], o["rv"] = r.get("donor"), r.get("rv")
    o["failed"], o["accepted"] = bool(r.get("failed")), bool(r.get("accepted"))
    o["trRp_EN"], o["nfork"] = r.get("trRp"), r.get("nfork")
    for k in META_KEYS:
        o[k] = (r.get("meta") or {}).get(k)
    if r.get("failed"):
        return o
    for T in COV_T:
        o[f"cov.{T}"] = (r.get("cov") or {}).get(T)
        o[f"cov_eff.{T}"] = (r.get("cov_eff") or {}).get(T)
    for w in WINDOWS:
        sw = (r.get("stats_win") or {}).get(w) or {}
        for k in SW_KEYS:
            o[f"sw.{w}.{k}"] = sw.get(k)
        x = (r.get("x") or {}).get(w) or {}
        for k in X_KEYS:
            o[f"x.{w}.{k}"] = x.get(k)
        m = (r.get("mech") or {}).get(w) or {}
        for k in MECH_KEYS:
            o[f"mech.{w}.{k}"] = m.get(k)
    o["mech.rho"] = (r.get("mech") or {}).get("rho")
    for w in WINDOWS:
        for k, v in ((r.get("det") or {}).get(w) or {}).items():
            o[f"det.{w}.{k}"] = v
    if bank:
        for w in WINDOWS:
            o[f"bank.{w}.n"] = bank[w]["n"]
            for yt in ("pos", "vel"):
                for k, v in zip(K_SET, bank[w][yt]):
                    o[f"bank.{w}.{yt}.{k}"] = float(v)
    return o


def write_table(path, rows, group_of):
    """rows: list of flatten() dicts (anonymised names).  Columns: HEAD, then every other key in first-seen order."""
    cols = list(HEAD)
    seen = set(cols) - {"group"}
    for o in rows:
        for k in o:
            if k not in seen:
                seen.add(k); cols.append(k)
    with gzip.open(path, "wt", newline="", compresslevel=9) as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for o in rows:
            o = dict(o); o["group"] = group_of(o["seed"])
            w.writerow([_fmt(o.get(c)) for c in cols])
    return cols


def read_runs(path, with_bank=True):
    """Table -> list of run dicts in the format of the frozen reader (scripts/r2_analyze.load_world), without 'seq', 'fork' and 'v2'.
    Run dicts also get 'bank' ({win: {'pos': array(10), 'vel': array(10), 'n': int}}) when the table has it."""
    import numpy as np
    import os
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path}: the per-run summaries of Experiment 2 are not part of the public repository; they are available from the author on request (see data/README.md)")
    runs = []
    with gzip.open(path, "rt", newline="") as f:
        rd = csv.DictReader(f)
        for row in rd:
            failed = row["failed"] == "1"
            r = dict(drive=row["trajectory"], seed=int(row["seed"]), label=row["label"], setting=row["setting"], donor=row["noise_day"] or None,
                     rv=_num(row["rv"]), failed=failed, accepted=row["accepted"] == "1", trRp=_num(row["trRp_EN"]))
            lb = row["label"]; cls = lb.split(":")[0] if ":" in lb else "none"
            r["cls"] = cls; r["val"] = float(lb.split(":")[1]) if ":" in lb else None
            nf = _num(row["nfork"]); r["nfork"] = None if nf is None else int(nf)
            r["meta"] = {k: row.get(k, "") for k in META_KEYS}
            if failed:
                runs.append(r); continue
            nan = float("nan")
            g = lambda c: (nan if row.get(c, "") == "" else float(row[c]))
            r["cov"] = {T: g(f"cov.{T}") for T in COV_T}; r["cov_eff"] = {T: g(f"cov_eff.{T}") for T in COV_T}
            r["stats_win"] = {w: {k: (int(g(f"sw.{w}.{k}")) if k in ("n_upd", "n_rej") and not math.isnan(g(f"sw.{w}.{k}")) else g(f"sw.{w}.{k}")) for k in SW_KEYS} for w in WINDOWS}
            r["x"] = {w: {k: g(f"x.{w}.{k}") for k in X_KEYS} for w in WINDOWS}
            r["mech"] = {w: {k: g(f"mech.{w}.{k}") for k in MECH_KEYS} for w in WINDOWS}
            r["mech"]["rho"] = g("mech.rho")
            det = {w: {} for w in WINDOWS}
            for c, v in row.items():
                if c.startswith("det.") and v != "":
                    _, w, k = c.split(".", 2)
                    det[w][k] = float(v)
            if any(det.values()):
                r["det"] = det
            if with_bank and row.get("bank.init.n", "") != "":
                r["bank"] = {w: dict(n=int(float(row[f"bank.{w}.n"])), **{yt: np.array([g(f"bank.{w}.{yt}.{k}") for k in K_SET]) for yt in ("pos", "vel")}) for w in WINDOWS}
            runs.append(r)
    return runs
