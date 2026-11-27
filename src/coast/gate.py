"""G0 acceptance criteria, WHITE_P3 s1.4 (the six criteria that replace "every trace x seed cell in [0.90, 0.99]").

Input `cells`: list of dict(drv, ph, seed, nis, yaw0, forks=[{rec:{T:(err,nees)}, ...}]) -- one per (trace, seed) run.

1. pooled coverage (all forks) inside [0.93, 0.97] for every T in REPORT_TS         (point estimate; drive-cluster bootstrap CI reported)
2. per-trace pooled coverage (>= 4 seeds) inside [0.90, 0.99] for every T and every trace
3. per-cell: coverage inside the 99.9 % band 0.95 +/- 3.29*sqrt(1.2*0.95*0.05/n) for at most 1 % of (cell, T) pairs
4. initial yaw error <= 10 deg in every run (pre-registered; NOT relaxed to 20 deg)
5. NIS per cell inside 2.00 +/- 0.15
6. literal per-cell [0.90, 0.99]: >= 95 % of cells pass at every T -- only meaningful with >= 150 forks per cell (median);
   below that the criterion is reported as N/A (it cannot pass for an ideal filter; WHITE_P3 s1.4 item 6).
"""
import numpy as np

from .inject import C95, REPORT_TS

Z999 = 3.29
VAR_INFL = 1.2
YAW_LIMIT_DEG = 10.0     # criterion 4 as pre-registered (the 20 deg of the first run was a post-hoc relaxation)
YAW_SIGMA_DEG = YAW_LIMIT_DEG   # backwards-compatible name


def _cov(forks, T):
    v = [f["rec"][T][1] <= C95 for f in forks if T in f["rec"]]
    return (float(np.mean(v)), len(v)) if v else (np.nan, 0)


def cluster_bootstrap_ci(cells, T, nboot=1000, seed=0):
    """95 % CI of pooled coverage, resampling DRIVES (the cluster) with replacement."""
    by = {}
    for c in cells:
        k = [f["rec"][T][1] <= C95 for f in c["forks"] if T in f["rec"]]
        d = by.setdefault(c["drv"], [0, 0]); d[0] += int(np.sum(k)); d[1] += len(k)
    arr = np.array(list(by.values()), float)
    rng = np.random.default_rng(seed); out = []
    for _ in range(nboot):
        s = arr[rng.integers(0, len(arr), len(arr))]
        out.append(s[:, 0].sum() / max(s[:, 1].sum(), 1))
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def evaluate(cells, Ts=REPORT_TS, init_sd=None):
    """Return (list of (id, name, status, detail), numbers dict).  status in PASS / FAIL / N/A."""
    res = []; num = {}
    # 1
    pooled = {}; ci = {}
    for T in Ts:
        allf = [f for c in cells for f in c["forks"]]
        pooled[T] = _cov(allf, T)[0]; ci[T] = cluster_bootstrap_ci(cells, T)
    ok1 = all(0.93 <= v <= 0.97 for v in pooled.values())
    ci_in = all(0.93 <= ci[T][0] and ci[T][1] <= 0.97 for T in Ts)
    res.append((1, "pooled coverage in [0.93,0.97], all T", "PASS" if ok1 else "FAIL",
                f"range {min(pooled.values()):.3f}-{max(pooled.values()):.3f}; drive-cluster 95% CI fully inside band: {ci_in}"))
    num["pooled"] = pooled; num["ci"] = ci
    # 2
    trs = sorted({(c["drv"], c["ph"]) for c in cells}); pt = {}
    nseed_min = min(sum(1 for c in cells if (c["drv"], c["ph"]) == t) for t in trs)
    for T in Ts:
        pt[T] = [(t, _cov([f for c in cells if (c["drv"], c["ph"]) == t for f in c["forks"]], T)[0]) for t in trs]
    bad = [(t, T, v) for T in Ts for t, v in pt[T] if not (0.90 <= v <= 0.99)]
    lo = min(v for T in Ts for _, v in pt[T]); hi = max(v for T in Ts for _, v in pt[T])
    res.append((2, "per-trace pooled coverage in [0.90,0.99], all T",
                "PASS" if (not bad and nseed_min >= 4) else "FAIL",
                f"{len(trs)} traces, >= {nseed_min} seeds each; range {lo:.3f}-{hi:.3f}; out of band: {len(bad)}"))
    num["per_trace"] = pt
    # 3
    tot = 0; out = 0; worst = 0.0
    for c in cells:
        for T in Ts:
            v, n = _cov(c["forks"], T)
            if n == 0:
                continue
            sd = np.sqrt(VAR_INFL * 0.95 * 0.05 / n); z = abs(v - 0.95) / sd
            tot += 1; out += z > Z999; worst = max(worst, z)
    frac = out / max(tot, 1)
    # WHITE_P3 s1.4 item 3 second clause: no cell whose initial yaw error exceeds the initial yaw sigma (when known)
    ysd = [c["yaw0"] for c in cells if init_sd is not None and abs(c["yaw0"]) > init_sd]
    res.append((3, "per-cell coverage in 99.9% binomial band (var x1.2): <= 1% outside, and no cell with |yaw0| > init sigma",
                "PASS" if (frac <= 0.01 and not ysd) else "FAIL",
                f"{out}/{tot} (cell,T) outside = {frac:.4f}; worst |z| {worst:.2f}; cells with |yaw0| > init_sd"
                f"({'n/a' if init_sd is None else init_sd}): {len(ysd)}"))
    # 4
    y = np.array([c["yaw0"] for c in cells])
    res.append((4, f"initial yaw error <= {YAW_LIMIT_DEG:.0f} deg in every run", "PASS" if np.abs(y).max() <= YAW_LIMIT_DEG else "FAIL",
                f"{len(y)} runs; sd {y.std():.2f} deg, max |.| {np.abs(y).max():.2f} deg, >10 deg: {int(np.sum(np.abs(y) > 10))}"))
    num["yaw0"] = y
    # 5
    nis = np.array([c["nis"] for c in cells if c["nis"] is not None])
    res.append((5, "NIS per cell in 2.00 +/- 0.15", "PASS" if (nis.min() >= 1.85 and nis.max() <= 2.15) else "FAIL",
                f"mean {nis.mean():.3f}, sd {nis.std():.3f}, range {nis.min():.2f}-{nis.max():.2f}"))
    # 6
    nf = np.array([len(c["forks"]) for c in cells]); nmed = float(np.median(nf))
    rates = {}
    for T in Ts:
        v = np.array([_cov(c["forks"], T)[0] for c in cells]); v = v[~np.isnan(v)]
        rates[T] = float(np.mean((v >= 0.90) & (v <= 0.99)))
    txt = " ".join(f"T{T}:{rates[T]:.2f}" for T in Ts)
    if nmed < 150:
        res.append((6, "literal per-cell [0.90,0.99], >=95% of cells (needs >=150 forks/cell)", "N/A",
                    f"median forks/cell {nmed:.0f} < 150, cannot be met even by an ideal filter; observed pass rates {txt}"))
    else:
        res.append((6, "literal per-cell [0.90,0.99], >=95% of cells (needs >=150 forks/cell)",
                    "PASS" if min(rates.values()) >= 0.95 else "FAIL", f"median forks/cell {nmed:.0f}; pass rates {txt}"))
    num["cell_pass"] = rates
    return res, num


PREREG = """Pre-registered criteria, WHITE_P3 s1.4 "修正後的 G0 判準" (verbatim; criterion 4 is the 10 deg value, see PROGRESS W3):
1. 池化覆蓋（以 drive 為叢集的 CI）在 T∈{1,2,5,10,20,30,45,60} 全部落入 [0.93, 0.97]。
2. 每條 trace 池化 ≥4 種子（≥400 個分叉）後落入 [0.90, 0.99]。
3. 每格（trace×種子）以「n 個分叉的 99.9% 二項帶（中心 0.95，方差乘 1.2）」判定：帶外格數 ≤1%，且沒有任何格的初始偏航誤差超過初始 σ。
4. 初始偏航誤差 ≤ 10°（WHITE_P3 原文寫「≤ 初始 σ（20°）」；本次依預先登記版本還原為 ≤10°，且 3 的「不超過初始 σ」另行檢查）。
5. NIS 每格平均在 2.00±0.15。
6. 若要保留「每格 ∈ [0.90, 0.99]」的字面形式，必須每格 ≥150 個分叉（理論通過率約 96–97%），且允許最多 5% 的格子不過。
"""


def format_report(res, num, header=""):
    L = [header, PREREG, "G0 synthetic gate -- WHITE_P3 s1.4 criteria", ""]
    for i, name, st, d in res:
        L.append(f"[{st:4s}] {i}. {name}\n         {d}")
    anyfail = any(r[2] == "FAIL" for r in res)
    L += ["", "VERDICT: " + ("FAIL" if anyfail else "PASS (criteria 1-5 pass; 6 per its applicability rule)"), ""]
    L.append("pooled coverage by T (95% drive-cluster bootstrap CI):")
    for T, v in num["pooled"].items():
        lo, hi = num["ci"][T]; L.append(f"  T={T:>2d}s  {v:.3f}  [{lo:.3f}, {hi:.3f}]")
    return "\n".join(L)
