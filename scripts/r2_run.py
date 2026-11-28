#!/usr/bin/env python
"""R2 runner (design: research/phase3/stage6/R2_DESIGN.md s8-s10; output format: R2_OUTPUT_SCHEMA.md).  One job = one world (drive, seed); one process = one shard.

  regress   design s8.3 checks (A) to (F): old-stream mode of the new code against the frozen c2 (bitwise), against the stored run-1 values, against the two existing record-keeping
            filters, the fixed t_off, the independence of the new streams, the independent re-implementation of the wiring.  Writes <out>/regress.json; exit 0 only if every check passes.
  smoke     one drive, seed outside the registered sets (5001): baseline cal + two fault cells.  Prints FORMAT information only (exit code, file names, shapes, dtypes, sizes,
            counts, NaN fractions) and, for the baseline cell, a PASS/FAIL (init accepted, 0.3 <= mean NIS <= 3.0, >= 800 updates) without any number (design s9 test-run ban).
  baseline  seeds 3009-3040: the only-baseline worlds (6 cells).  REFUSES to start unless the freeze manifest verifies and every seed is a pre-registered baseline seed.
  formal    seeds 3003-3008: the fault worlds (100 cells).  Same requirements.

  python -I scripts/r2_run.py --mode smoke --out runs/r2_smoke --seeds 5001 --drives 0
  python -I scripts/r2_run.py --mode baseline --out runs/r2_formal_20261128 --shard 3/10 --manifest-sha <sha>
  --shard i/N : this process runs the worlds j (j-th world in the order sorted by (drive, seed)) with j mod N == i; the results do not depend on N.
  Resume: a world is finished when its .done exists, matches the current run identity (manifest sha, versions, mode, tend, pool, R table, t_off file) and the three files match its sizes and sha256;
  a world without .done is (re)computed; a world whose .done does not match makes the shard REFUSE (nothing is skipped or overwritten).  One lock file per shard (lock_<i>_<N>) prevents a double start.  Failed worlds: the traceback goes to <out>/errors/, nothing is written to
  worlds/, the shard continues; exit code 1 at the end.   --status prints the number of finished and remaining worlds of this shard.
Data: $COAST_RAW / $COAST_DERIVED as for scripts/c2_run.py (GSDC 2020 development set only)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, fcntl, hashlib, importlib.util, json, platform, sys, time, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
import numpy as np
from coast import c2, c3_freeze as FZ, c5_b1 as B, r2
import r2_freeze as FRZ

# ------------------------------------------------------------------------------------------------------------------ constants (travel with this file into the freeze manifest; design s8.2, s9)
C3_MANIFEST = "research/phase3/stage4/C3_FREEZE_MANIFEST.json"
C3_MANIFEST_SHA = "ff4fc3d97ee5592ead5eb0babcf54331c0e2f7b3e954b46639e0adb226906b5b"      # recorded in research/phase3/stage4/PROGRESS.md (C3 freeze value)
C5_MANIFEST = "research/phase3/stage5/C5_FREEZE_MANIFEST.json"
C5_MANIFEST_SHA = "427187d7261b7bacc608f4bd3d3416b8b2498f678a6657562b46cc6eb6f2561d"      # recorded in research/phase3/stage4/PROGRESS.md (C5 freeze value)
R2_MANIFEST = "research/phase3/stage6/R2_FREEZE_MANIFEST.json"
REGRESS_REF = FRZ.REGRESS_REF
TOFF = FRZ.TOFF
RESID_DIR = "runs/wls_20261024/out2/wls_out"
RTABLE = "runs/r_est_20261024/R_table.csv"
MODE_SEEDS = {"formal": r2.FAULT_SEEDS, "baseline": r2.BASELINE_SEEDS, "smoke": (r2.SMOKE_SEED,)}
E_N = 4096                              # (E): samples per generator
E_CORR_MAX = 0.08                       # (E): |corr| bound (5 standard errors)
B_REL_TOL = 1e-9                        # (B) tight layer: nis_mean (both windows) and rv, relative difference against the stored run-1 values
B_FORK_RTOL = 1e-6                      # (B) fork layer: |a - b| <= B_FORK_RTOL * |b| + B_FORK_ATOL for the fork columns err{T}, nees{T} (cross-platform floating-point layer, review M1)
B_FORK_ATOL = 1e-12
B_COVER_GUARD = 100.0                   # (B) the stored NEES must lie at least B_COVER_GUARD * B_FORK_RTOL (relative) away from the 95 % coverage bound, so that equal coverage flags are not luck
LOCK_PREFIX = "lock_"                   # per-shard lock file (review O2)
DEFAULT_TEND = 1500.0
C_TOL = 1e-12                           # (C): tolerance against the two record-keeping filters
T_ABS_TOL = 0.002                       # t_abs nearest-neighbour matching tolerance (design s2.4 b)
SMOKE_PASS_RANGE = (0.3, 3.0)           # design s9: baseline-only PASS / FAIL check
SMOKE_MIN_UPD = 800


# ------------------------------------------------------------------------------------------------------------------ inputs
def pool_arrays(d):
    return FRZ.pool_arrays(d)


def load_inputs(resid_dir=None, rtable=None, toff=None):
    arrays = pool_arrays(str(resid_dir or ROOT / RESID_DIR))
    pool = B.pool_from_arrays(arrays)
    rcal = c2.load_R(str(rtable or ROOT / RTABLE))
    t_off = json.load(open(toff or ROOT / TOFF))
    return pool, rcal, t_off, B.pool_digest(arrays)


# ------------------------------------------------------------------------------------------------------------------ freeze verification (design s8.2, s8.4 item 9, s9)
def check_freeze(manifest_path, manifest_sha, *, pool_digest, root=ROOT, env=None, seeds=None, extra=((C3_MANIFEST, C3_MANIFEST_SHA), (C5_MANIFEST, C5_MANIFEST_SHA))):
    """List of problems (empty = verified): every file of the R2 manifest and the manifest's own sha256 (c3_freeze.verify), the noise-pool digest, Python / numpy / scipy versions, the
    registered seed sets recorded in the manifest, and the C3 and C5 manifests (their sha256 are constants of this file) with every file they list."""
    bad = list(FZ.verify(str(root), str(manifest_path), manifest_sha))
    if not os.path.exists(manifest_path):
        return bad
    m = json.load(open(manifest_path))
    if m.get("pool_digest") != pool_digest:
        bad.append("noise-pool digest differs from the frozen one")
    if m.get("env") != (env or FRZ.current_env()):
        bad.append(f"package versions differ from the frozen ones: frozen {m.get('env')}, now {env or FRZ.current_env()}")
    if m.get("seeds") != (seeds if seeds is not None else FRZ.registered_seeds()):
        bad.append("registered seed sets differ from the frozen ones")
    for (rel, sha), key in zip(extra, ("c3_manifest_sha", "c5_manifest_sha")):
        if m.get(key) != sha:
            bad.append(f"manifest records a different {key}")
        bad += [f"{rel}: {p}" for p in FZ.verify(str(root), str(Path(root) / rel), sha)]
    return bad


def check_seeds(mode, seeds):
    """List of problems.  formal / baseline only accept pre-registered seeds of their own group; smoke refuses every registered seed."""
    seeds = [int(s) for s in seeds]
    if mode in ("formal", "baseline"):
        return [f"seed {s} is not a registered {mode} seed" for s in seeds if s not in MODE_SEEDS[mode]]
    return [f"smoke seed {s} lies in the registered sets" for s in seeds if s in r2.REGISTERED_SEEDS]


# ------------------------------------------------------------------------------------------------------------------ worlds and shards
def world_list(drives, seeds):
    """All worlds of a run sorted by (drive, seed): the index j of this list defines the shard (j mod N)."""
    return sorted((d, int(s)) for d in drives for s in seeds)


def select_shard(worlds, i, n):
    """Worlds of shard i of n: the j-th world of the sorted list with j mod n == i (design s8.1)."""
    if not (n >= 1 and 0 <= i < n):
        raise ValueError(f"bad shard {i}/{n}")
    return [w for j, w in enumerate(worlds) if j % n == i]


def parse_shard(s):
    i, n = s.split("/"); return int(i), int(n)


def plan_for(mode):
    return {"formal": r2.plan_r2, "baseline": r2.plan_baseline_r2, "smoke": r2.plan_smoke_r2}[mode]()


def process_world(drv, seed, mode, *, pool, rcal, t_off, tend=1500.0, truth=None, ph=None, plan=None, **kw):
    """Run all cells of world (drive, seed) with the plan of `mode`; fixed window start t_off (never probed).  Returns the run_world_r2 dict plus 'secs' (world wall seconds)."""
    t = time.time()
    ph = ph or c2.pick_phone(drv)
    res = r2.run_world_r2(drv, ph, seed, plan if plan is not None else plan_for(mode), pool=pool, rcal=rcal, tend=tend, truth=truth, t_off=t_off, mode="new", **kw)
    res["secs_world"] = time.time() - t
    return res


def _jd(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(f"not JSON serialisable: {type(o)}")


def _sha(path):
    return FZ.sha256_file(str(path))


IDENT_KEYS = ("mode", "manifest_sha", "tend", "pool_digest", "rtable_sha256", "toff_sha256", "python", "numpy", "scipy")


def make_ident(mode, manifest_sha="", tend=DEFAULT_TEND, pool_digest="", rtable=None, toff=None):
    """What a finished world must have been produced with (review M2, O4): mode, the sha256 of the frozen manifest (empty for smoke), the window length, the noise-pool digest, the sha256 of the
    R table and of the fixed t_off file, and the Python / numpy / scipy versions.  Written into every `.done`; a restart only skips a world whose `.done` matches the current ident."""
    return dict(mode=mode, manifest_sha=manifest_sha, tend=float(tend), pool_digest=pool_digest, rtable_sha256=_sha(rtable or ROOT / RTABLE), toff_sha256=_sha(toff or ROOT / TOFF), **FRZ.current_env())


def world_state(outdir, tag, ident=None):
    """('absent', '') = no .done (the world is computed / recomputed); ('done', '') = finished and consistent; ('stale', reason) = a .done exists but is unreadable, belongs to a different
    run identity (manifest sha, package versions, mode, tend, pool, R table, t_off file; only checked when `ident` is given), or its files are missing / changed (size or sha256).
    A stale world must neither be skipped nor silently overwritten (design s10: only a run whose program and environment match the manifest may resume)."""
    W = Path(outdir) / "worlds"; dp = W / f"{tag}.done"
    if not dp.exists():
        return "absent", ""
    try:
        d = json.load(open(dp))
    except Exception as e:
        return "stale", f"unreadable .done ({e})"
    if ident is not None:
        for k in IDENT_KEYS:
            if d.get(k) != ident[k]:
                return "stale", f"{k}: recorded {d.get(k)!r}, now {ident[k]!r}"
    for name, info in d.get("files", {}).items():
        f = W / name
        if not f.exists():
            return "stale", f"{name} missing"
        if f.stat().st_size != info["bytes"] or _sha(f) != info["sha256"]:
            return "stale", f"{name} differs from the .done record"
    if len(d.get("files", {})) != 3:
        return "stale", "the .done does not list three files"
    return "done", ""


def is_done(outdir, tag, ident=None):
    return world_state(outdir, tag, ident)[0] == "done"


# ------------------------------------------------------------------------------------------------------------------ per-shard lock (review O2)
class LockError(RuntimeError):
    pass


_LOCK_FDS = {}


def acquire_lock(outdir, i, n, log=print):
    """Per-shard lock <out>/lock_<i>_<n> held with fcntl.flock (review O2, round-2 P1): the kernel owns the lock, so a process that dies releases it automatically and no process ever decides
    from the file content whether a holder is alive (an empty file just created by another starter cannot be mistaken for a stale lock).  The file content (pid, /proc start ticks, start time)
    is informational.  A lock file nobody holds is stale and is taken over (logged); a held lock, or a held lock of another shard count in the same directory, makes the run refuse (LockError).
    Returns the lock path; release with release_lock."""
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True); path = out / f"{LOCK_PREFIX}{i}_{n}"
    for other in sorted(out.glob(f"{LOCK_PREFIX}*")):
        if other == path or other.name.rsplit("_", 1)[-1] == str(n):
            continue                                                                                   # same shard count: different shards run side by side
        try:
            ofd = os.open(other, os.O_RDONLY)
        except OSError:
            continue
        try:
            fcntl.flock(ofd, fcntl.LOCK_SH | fcntl.LOCK_NB)
            fcntl.flock(ofd, fcntl.LOCK_UN)
        except BlockingIOError:
            raise LockError(f"{other.name} is held by a live process (another shard count in the same directory)")
        finally:
            os.close(ofd)
    for attempt in range(5):
        fd = os.open(path, os.O_CREAT | os.O_RDWR)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            try:
                held = open(path).read().strip()
            except OSError:
                held = ""
            os.close(fd)
            raise LockError(f"{path.name} is held by a live process {held or '(content not written yet)'}")
        try:
            same = os.fstat(fd).st_ino == os.stat(path).st_ino                                          # the holder before us may have unlinked the file after we opened it
        except FileNotFoundError:
            same = False
        if not same:
            os.close(fd); continue
        old = os.pread(fd, 4096, 0).decode(errors="replace").strip()
        if old:
            log(f"taking over the stale lock {path.name} (previous holder: {old[:120]})")
        os.ftruncate(fd, 0)
        os.pwrite(fd, json.dumps(dict(pid=os.getpid(), start_ticks=_proc_start(os.getpid()), started=time.strftime("%Y-%m-%d %H:%M:%S"))).encode(), 0); os.fsync(fd)
        _LOCK_FDS[str(path)] = fd
        return path
    raise LockError(f"could not take the lock {path.name}")


def release_lock(path):
    """Remove the lock file, then release the flock (closing the descriptor)."""
    fd = _LOCK_FDS.pop(str(path), None)
    try:
        Path(path).unlink()
    except FileNotFoundError:
        pass
    if fd is not None:
        os.close(fd)


def _proc_start(pid):
    """Start time (clock ticks since boot) of process pid from /proc, None if unknown (informational)."""
    try:
        with open(f"/proc/{pid}/stat") as f:
            return int(f.read().rsplit(")", 1)[1].split()[19])
    except Exception:
        return None


def check_args(a):
    """formal / baseline accept only the default values of the parameters that change a result (review O4): window length, R table, noise-pool directory, raw / derived data locations, a drive subset."""
    bad = []
    if a.tend != DEFAULT_TEND:
        bad.append(f"--tend {a.tend} (only {DEFAULT_TEND:g} is allowed)")
    if Path(a.rtable).resolve() != (ROOT / RTABLE).resolve():
        bad.append(f"--rtable {a.rtable}")
    if Path(a.resid_dir).resolve() != (ROOT / RESID_DIR).resolve():
        bad.append(f"--resid-dir {a.resid_dir}")
    if a.raw or a.derived:
        bad.append("--raw / --derived")
    if a.drives:
        bad.append("--drives (a drive subset changes the shard assignment)")
    return bad


def check_run_config(out, mode, seeds):
    """All shards of one mode in one output directory must use the same seed list (otherwise j mod N assigns worlds differently).  The first invocation records it (exclusive create)."""
    path = Path(out) / f"run_config_{mode}.json"; cfg = dict(mode=mode, seeds=sorted(int(s) for s in seeds))
    try:
        with open(path, "x") as f:
            json.dump(cfg, f)
        return []
    except FileExistsError:
        old = json.load(open(path))
        return [] if old == cfg else [f"seed list differs from {path.name}: recorded {old['seeds']}, now {cfg['seeds']}"]


def clean_tmp(outdir, tag):
    for p in (Path(outdir) / "worlds").glob(f"{tag}.*.tmp"):
        p.unlink()
    for p in (Path(outdir) / "worlds").glob(f"{tag}.tmp*"):
        p.unlink()


def write_world(outdir, drv, seed, mode, res, ident=None):
    """Write the three world files (each to <name>.tmp, then renamed) and finally `.done` (also via .tmp).  Content: R2_OUTPUT_SCHEMA.md s3-s6.  Returns the .done dict."""
    W = Path(outdir) / "worlds"; W.mkdir(parents=True, exist_ok=True); tag = f"{drv}_s{seed}"
    names = dict(jsonl=f"{tag}.jsonl", forks=f"{tag}.forks.npz", series=f"{tag}.series.npz")
    for c in res["cells"]:
        c["mode"] = mode
        if "fork_key" in c:
            c["fork_file"] = names["forks"]
        if "series_key" in c:
            c["series_file"] = names["series"]
    tmp = {k: W / (v + ".tmp") for k, v in names.items()}
    with open(tmp["jsonl"], "w") as f:
        for c in res["cells"]:
            f.write(json.dumps(c, default=_jd) + "\n")
    with open(tmp["forks"], "wb") as f:
        np.savez_compressed(f, cols=np.array(r2.FORK_COLS_R2), **res["forks"])
    ser = {"cols": np.array(r2.SERIES_COLS)}
    for k, s in res["series"].items():
        ser[k + ":t"] = s["t"]; ser[k + ":ci"] = s["ci"]; ser[k + ":s"] = s["s"]; ser[k + ":x"] = s["x"]
    with open(tmp["series"], "wb") as f:
        np.savez_compressed(f, **ser)
    files = {}
    for k, name in names.items():
        p = tmp[k]
        dig = r2.content_digest_bytes(p) if k == "jsonl" else r2.content_digest_npz(p)
        files[name] = dict(bytes=p.stat().st_size, sha256=_sha(p), digest=dig)
    for k, name in names.items():
        os.replace(tmp[k], W / name)
    done = dict(drive=drv, seed=int(seed), world=tag, mode=mode, n_cells=len(res["cells"]), secs=res.get("secs_world", 0.0), secs_per_cell=res["secs"], secs_prepare=res["secs_prepare"],
                files=files)
    done.update(ident if ident is not None else make_ident(mode))
    dt = W / f"{tag}.done.tmp"
    with open(dt, "w") as f:
        json.dump(done, f, indent=1, sort_keys=True); f.write("\n")
    os.replace(dt, W / f"{tag}.done")
    return done


# ------------------------------------------------------------------------------------------------------------------ smoke report (format information only; design s9 test-run ban)
def smoke_report(outdir, drv, seed, res):
    """Print file names / sizes, array shapes and dtypes, update counts, NaN fractions, and PASS / FAIL for the baseline cell.  Never prints any statistic of a fault cell."""
    W = Path(outdir) / "worlds"; tag = f"{drv}_s{seed}"
    print(f"smoke world {tag}: files")
    for p in sorted(W.glob(f"{tag}.*")):
        print(f"  {p.name}  {p.stat().st_size} B")
    ser = np.load(W / f"{tag}.series.npz"); fk = np.load(W / f"{tag}.forks.npz")
    print("  series cols", len(ser["cols"]), "fork cols", len(fk["cols"]))
    cells = [json.loads(l) for l in open(W / f"{tag}.jsonl")]
    print("  jsonl fields (first record):", ",".join(cells[0].keys()))
    for c in cells:
        key = f"{c['label']}@{c['setting']}"
        if c.get("failed"):
            print(f"  cell {key}: FAILED prepare"); continue
        x = ser[key + ":x"]; base = c["label"] == "base"
        # counts and NaN fractions only for the baseline cell: for a fault cell n_epoch - n_epoch_acc would be its number of gated-out updates (review O7)
        print(f"  cell {key}: t {ser[key + ':t'].dtype}{ser[key + ':t'].shape} ci {ser[key + ':ci'].dtype}{ser[key + ':ci'].shape} s {ser[key + ':s'].dtype}{ser[key + ':s'].shape} x {x.dtype}{x.shape}"
              + (f" n_epoch_acc {c['n_epoch_acc']} x_nan_frac {float(np.isnan(x).mean()):.3f}" if base else "")
              + f" forks {fk[c['fork_key']].shape if 'fork_key' in c else 'none'}")
    for c in cells:
        if c["label"] == "base" and c["setting"] == "cal":
            lo, hi = SMOKE_PASS_RANGE
            ok = bool(c["init"].get("accepted")) and lo <= c["stats"]["nis_mean"] <= hi and c["stats"]["n_upd"] >= SMOKE_MIN_UPD
            print("  baseline-cell check:", "PASS" if ok else "FAIL")
            return ok
    return False


# ------------------------------------------------------------------------------------------------------------------ regression checks (design s8.3)
def diff(a, b):
    """(number of mismatching leaves, max abs difference) of two nested structures; floats compared exactly (nan == nan)."""
    if isinstance(a, dict) or isinstance(b, dict):
        if not (isinstance(a, dict) and isinstance(b, dict)) or set(a) != set(b):
            return 1, float("inf")
        n, m = 0, 0.0
        for k in a:
            dn, dm = diff(a[k], b[k]); n += dn; m = max(m, dm)
        return n, m
    if isinstance(a, (list, tuple, np.ndarray)) or isinstance(b, (list, tuple, np.ndarray)):
        x, y = np.asarray(a), np.asarray(b)
        if x.shape != y.shape:
            return 1, float("inf")
        if x.dtype.kind in "fiub" and y.dtype.kind in "fiub":
            x, y = x.astype(float), y.astype(float)
            bad = ~((x == y) | (np.isnan(x) & np.isnan(y)))
            return int(bad.sum()), float(np.max(np.abs(x[bad] - y[bad]))) if bad.any() else 0.0
        return int((x != y).sum()), 0.0
    if isinstance(a, str) or isinstance(b, str) or a is None or b is None:
        return (0, 0.0) if a == b else (1, float("inf"))
    x, y = float(a), float(b)
    if x == y or (np.isnan(x) and np.isnan(y)):
        return 0, 0.0
    return 1, abs(x - y)


A_KEYS = ("init", "stats", "stats_win", "cov", "cov_eff", "nfork", "nfork_eff", "unhealed_rate", "yaw_fork_med", "e0_med", "rv", "rstar_conv", "rstar_nev", "rstar_nis_tuned", "donor", "t_off")


def compare_A(c, r, fork_r):
    """(A): frozen c2 cell record `c` (with fork_arr) against the R2 old-mode record `r` and its fork array: all A_KEYS and the 32 original fork columns; tolerance 0.  -> (n_bad, max_diff, n_fields)."""
    nb, md, nf = 0, 0.0, 0
    for k in A_KEYS:
        if (k in c) != (k in r):
            nb += 1; md = float("inf"); continue
        if k in c:
            dn, dm = diff(c[k], r[k]); nb += dn; md = max(md, dm); nf += 1
    dn, dm = diff(c["fork_arr"], fork_r[:, :len(c2.FORK_COLS)]); nb += dn; md = max(md, dm); nf += c["fork_arr"].size
    return nb, md, nf


def match_t(ta, tb, shift=0.0, tol=T_ABS_TOL):
    """Number of entries of ta that have a nearest neighbour in tb + shift within tol (the t_abs matching of design s2.4 b)."""
    ta, tb = np.asarray(ta, float), np.asarray(tb, float) + shift
    if len(ta) == 0 or len(tb) == 0:
        return 0
    return int(sum(np.min(np.abs(tb - t)) < tol for t in ta))


def _rel(x, y):
    x = np.asarray([np.nan if v is None else v for v in np.atleast_1d(x)], float); y = np.asarray([np.nan if v is None else v for v in np.atleast_1d(y)], float)
    if x.shape != y.shape or (np.isfinite(x) != np.isfinite(y)).any():
        return float("inf")
    both = np.isfinite(x) & np.isfinite(y)
    return float(np.max(np.abs(x[both] - y[both]) / np.maximum(np.abs(y[both]), 1e-300))) if both.any() else 0.0


def compare_B(rec, fork_r, refc, tol=B_REL_TOL, rtol=B_FORK_RTOL, atol=B_FORK_ATOL, guard=B_COVER_GUARD):
    """(B): R2 old-mode cell against the stored run-1 cell `refc` (r2_regress_ref.json), three layers (review M1):
      exact  : n_upd, n_rej, nfork, every coverage value (cell level cov / cov_eff and the fork columns cov{T}) equal (tolerance 0);
      tight  : nis_mean of both windows and rv, relative difference <= tol (1e-9);
      fork   : fork columns err{T}, nees{T}: |a - b| <= rtol * |b| + atol (1e-6, 1e-12) AND the stored NEES lies at least guard * rtol (relative) away from the 95 % coverage bound
               chi2_2(0.95) = c2.C95 (otherwise the equality of the coverage flags would not be protected by the tolerance: the column fails).
    -> dict(bad_exact, bad_tight, bad_fork [lists of strings], n_fields, by = max relative difference per float class (nis_mean, rv, err, nees), fork_ratio = max |a-b| / (rtol|b|+atol),
    guard_min = smallest relative distance of a stored NEES from the coverage bound)."""
    ex, ti, fo, nf = [], [], [], 0
    by = dict(nis_mean=0.0, rv=0.0, err=0.0, nees=0.0); ratio = 0.0; gmin = float("inf")
    for name, a, b in (("n_upd", rec["stats"]["n_upd"], refc["n_upd"]), ("n_rej", rec["stats"]["n_rej"], refc["n_rej"]), ("nfork", rec["nfork"], refc["nfork"])):
        nf += 1
        if a != b:
            ex.append(f"{name} {a} != {b}")
    for field in ("cov", "cov_eff"):
        for T in c2.KEEP_T:
            nf += 1; a, b = rec[field][T], refc[field][str(T)]
            if not (a == b or (np.isnan(a) and np.isnan(b))):
                ex.append(f"{field}{T} {a} != {b}")
    ix = {c: i for i, c in enumerate(r2.FORK_COLS_R2)}
    for name, a, b in (("nis_mean_init", rec["stats_win"]["init"]["nis_mean"], refc["nis_mean_init"]), ("nis_mean_bias", rec["stats_win"]["bias"]["nis_mean"], refc["nis_mean_bias"]), ("rv", rec["rv"], refc["rv"])):
        nf += 1; r = _rel(a, b); k = "rv" if name == "rv" else "nis_mean"; by[k] = max(by[k], r)
        if not r <= tol:
            ti.append(f"{name} rel {r:.2e}")
    for name, vals in refc["cols"].items():
        if name == "t":
            continue
        nf += len(vals); col = fork_r[:, ix[name]]
        x = np.asarray([np.nan if v is None else v for v in vals], float)
        if name.startswith("cov"):
            if x.shape != col.shape or not np.array_equal(x, col, equal_nan=True):
                ex.append(f"{name} differs")
            continue
        k = "err" if name.startswith("err") else "nees"
        if x.shape != col.shape or (np.isfinite(x) != np.isfinite(col)).any():
            fo.append(f"{name} shape / nan pattern"); continue
        m = np.isfinite(x)
        by[k] = max(by[k], _rel(col, vals))
        if m.any():
            lim = rtol * np.abs(x[m]) + atol; ratio = max(ratio, float(np.max(np.abs(col[m] - x[m]) / lim)))
            if (np.abs(col[m] - x[m]) > lim).any():
                fo.append(f"{name} |a-b| exceeds {rtol:g}|b|+{atol:g}")
        if k == "nees" and m.any():
            d = float(np.min(np.abs(x[m] - c2.C95) / c2.C95)); gmin = min(gmin, d)
            if d < guard * rtol:
                fo.append(f"{name} stored NEES within {d:.1e} (relative) of the coverage bound (guard {guard * rtol:.0e})")
    return dict(bad_exact=ex, bad_tight=ti, bad_fork=fo, bad=ex + ti + fo, n_fields=nf, by=by, fork_ratio=ratio, guard_min=gmin)


def _load_tests_module():
    """tests/test_r2.py provides the independent re-implementation (F) and the biasdrift_late check of (A); the script loads it by path."""
    sys.path.insert(0, str(ROOT / "tests"))
    spec = importlib.util.spec_from_file_location("test_r2_module", ROOT / "tests" / "test_r2.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def b_summary(rs, missing=()):
    """Aggregate several compare_B results (one per stored cell) of a world or of the whole regression: counts per layer, maxima per float class."""
    by = {}
    for r in rs:
        by = {k: max(by.get(k, 0.0), v) for k, v in r["by"].items()}
    return dict(cells=len(rs), fields=sum(r["n_fields"] for r in rs), bad=sum(len(r["bad"]) for r in rs) + len(missing), bad_exact=sum(len(r["bad_exact"]) for r in rs), bad_tight=sum(len(r["bad_tight"]) for r in rs),
                bad_fork=sum(len(r["bad_fork"]) for r in rs), by=by, fork_ratio=max([r["fork_ratio"] for r in rs] or [0.0]), guard_min=min([r["guard_min"] for r in rs] or [float("inf")]),
                bad_cells=list(missing) + [f"{r['key']}: {r['bad'][:3]}" for r in rs if r["bad"]])


def regress_plan_c2():
    """Cells of the regression fault world as c2.run_world plan (no rfix; c2 cannot run it), and the R2 plan (with rfix; delay:0.001 WITH forks so that it is comparable)."""
    f = c2.fault
    p = [(f(), ["cal", "cons", "rstar", "cal_ng", "rstar_ng"]), (f("biasdrift", 16), ["cal", "rstar"]), (f("gap", 4.0), ["cal", "rstar"]), (f("delay", 0.5), ["cal"]),
         (f("colorR", 120.0), ["cal"]), (f("lever", 16.0), ["cal", "cal_ng"]), (f("offset", 16.0), ["cal"]), (f("rscale", 4.0), ["cal"]), (f("transpose", 1), ["cal"]), (f("yaw90", 1), ["cal"]),
         (f("qscale", 0.3), ["cal", "cons", "rstar"]), (f("delay", r2.TINY_DELAY), ["cal"])]
    return p


def regress_plan_r2():
    p = [(flt, list(st)) for flt, st in regress_plan_c2()]
    p[0] = (p[0][0], p[0][1] + ["rfix"]); p[1] = (p[1][0], p[1][1] + ["rfix"])
    return p


C_CELLS = (("base", "cal", 1.0, True), ("base", "rfix", 0.55, True), ("biasdrift:16", "cal", 1.0, True), ("gap:4", "cal", 1.0, True), ("lever:16", "cal_ng", 1.0, False), ("colorR:120", "cal", 1.0, True))


def regress_world(drv, seed, ref_world, *, pool, rcal, t_off, tend=1500.0, c_checks=True, log=print):
    """(A), (B), (C) for one world.  Returns dict of per-check results."""
    ph = c2.pick_phone(drv); toff = t_off[drv]
    t = time.time()
    plan_c = regress_plan_c2(); plan_r = regress_plan_r2()
    cc = c2.run_world(drv, ph, seed, plan_c, pool=pool, rcal=rcal, tend=tend, t_off=toff, donor_rule="balanced")
    w_c = c2.make_world(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, noise="boot", t_off=toff, donor_rule="balanced")
    # rfix cells: c2.prepare + c2.run_filter(prep, 0.55, gate=True) + c2.cell_record (c2.run_world has no rfix; c2.py:464)
    for lbl, flt in (("base", c2.fault()), ("biasdrift:16", c2.fault("biasdrift", 16))):
        prep = c2.prepare(w_c, flt); run = c2.run_filter(prep, r2.R_SETTINGS_R2["rfix"], gate=True)
        cc.append(c2.cell_record(prep, "rfix", r2.R_SETTINGS_R2["rfix"], run))
    cmap = {f"{c['label']}@{c['setting']}": c for c in cc if not c.get("failed")}
    log(f"    c2 side {time.time() - t:.0f}s")
    t = time.time()
    rr = r2.run_world_r2(drv, ph, seed, plan_r, pool=pool, rcal=rcal, tend=tend, t_off=toff, mode="old", series=True, nofork_labels=())
    rmap = {f"{c['label']}@{c['setting']}": c for c in rr["cells"] if not c.get("failed")}
    log(f"    r2 old-mode side {time.time() - t:.0f}s")
    out = dict(drive=drv, seed=seed)
    # (A)
    nb = nf = 0; md = 0.0; cells = 0; bad_cells = []
    for key, c in cmap.items():
        if key not in rmap:
            nb += 1; bad_cells.append(key + " (missing in r2)"); continue
        dn, dm, nff = compare_A(c, rmap[key], rr["forks"][key]); nb += dn; md = max(md, dm); nf += nff; cells += 1
        if dn:
            bad_cells.append(key)
    if set(rmap) - set(cmap):
        nb += 1; bad_cells.append("extra r2 cells " + ",".join(sorted(set(rmap) - set(cmap))))
    # t_abs matching: delay:0.5 forks against the base forks of the same world, by t_abs nearest neighbour
    fb, fd = rr["forks"]["base@cal"], rr["forks"]["delay:0.5@cal"]; ix = r2.FORK_COLS_R2.index("t_abs")
    out["A"] = dict(cells=cells, fields=nf, bad=nb, max_diff=md, bad_cells=bad_cells, t_abs_match=match_t(fd[:, ix], fb[:, ix]), t_abs_nfork=len(fd))
    # (B) against stored run-1 values (three layers: exact / tight / fork)
    rb = []; miss = []
    for key, refc in ref_world.items():
        if key not in rmap:
            miss.append(key + " (missing)"); continue
        r = compare_B(rmap[key], rr["forks"][key], refc); r["key"] = key; rb.append(r)
    tb, td = ref_world["base@cal"]["cols"]["t"], ref_world["delay:0.5@cal"]["cols"]["t"]
    out["B"] = dict(**b_summary(rb, miss), delay_t_match=match_t(tb, td, 0.5), delay_nfork=len(td), delay_t_match_naive=match_t(tb, td, 0.0))
    # (C) series against the two record-keeping filters, status == 1 and t >= t_stat0, before the float32 cast
    if c_checks:
        import c2_supp_lib as S, c2_velnis_lib as V
        nbC = 0; mdC = 0.0; nC = 0; badC = []
        w_r = r2.make_world_r2(drv, ph, seed, pool=pool, rcal=rcal, tend=tend, t_off=toff, mode="old")
        flts = {f["label"]: f for f, _ in plan_r}
        for lbl, setting, rv, gate in C_CELLS:
            prep_c = c2.prepare(w_c, flts[lbl]); prep_r = r2.prepare_r2(w_r, flts[lbl])
            run_r = r2.run_filter_r2(prep_r, rv, gate=gate, forks=False, series=True, keep64=True)
            ex = S.run_filter_ex(prep_c, rv, gate=gate, forks=False)["series"]; ve = V.run_filter_vel(prep_c, rv, gate=gate)["series"]
            s, t_, nis64, X = run_r["series"]["s"], run_r["series"]["t"], run_r["nis64"], run_r["x64"]
            m = (s == 1) & (t_ >= run_r["t_stat0"]); cx = {c: X[m, i] for i, c in enumerate(r2.SERIES_COLS)}
            for name, a, b in (("nis_pos vs run_filter_ex", nis64[m, 0], ex["nis"]), ("nis_pos vs run_filter_vel", nis64[m, 0], ve["nis"]), ("nis_vel vs run_filter_vel", nis64[m, 1], ve["nisv"]),
                               ("ze vs run_filter_ex", cx["nu_E"] / np.sqrt(cx["S_EE"]), ex["ze"]), ("zn vs run_filter_ex", cx["nu_N"] / np.sqrt(cx["S_NN"]), ex["zn"]),
                               ("ba vs run_filter_ex", np.c_[cx["ba_x"], cx["ba_y"], cx["ba_z"]], ex["ba"]), ("bg vs run_filter_ex", np.c_[cx["bg_x"], cx["bg_y"], cx["bg_z"]], ex["bg"]),
                               ("chib vs run_filter_ex", cx["chib"], ex["chib"])):
                nC += len(b)
                if a.shape != b.shape:
                    nbC += 1; badC.append(f"{lbl}@{setting} {name}: shape"); mdC = float("inf"); continue
                d = float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300))) if len(b) else 0.0; mdC = max(mdC, d)
                if not d <= C_TOL:
                    nbC += 1; badC.append(f"{lbl}@{setting} {name}: rel {d:.2e}")
        out["C"] = dict(cells=len(C_CELLS), updates=nC, bad=nbC, max_rel=mdC, bad_cells=badC)
    return out


def check_E_generators(drives, seeds):
    """(E) first part: 63 pairs of generators drawn directly from r2.new_rng(drive, seed, comp).standard_normal(4096): (i) same seed, different drive (3 pairs x 7 comps), (ii) same drive,
    different seed (3 x 7), (iii) same (drive, seed), different comp (21 pairs).  Every pair must not be bitwise equal and |corr| < 0.08.  -> dict(pairs, max_abs_corr, n_equal, n_corr_fail)."""
    d3, s3 = list(drives)[:3], list(seeds)[:3]
    pairs = []
    comps = range(1, r2.MAX_COMP + 1)
    for c in comps:
        for i in range(3):
            for j in range(i + 1, 3):
                pairs.append(((d3[i], s3[0], c), (d3[j], s3[0], c)))
                pairs.append(((d3[0], s3[i], c), (d3[0], s3[j], c)))
    for ca in comps:
        for cb in comps:
            if ca < cb:
                pairs.append(((d3[0], s3[0], ca), (d3[0], s3[0], cb)))
    mx = 0.0; neq = 0; nfail = 0
    for a, b in pairs:
        x = r2.new_rng(*a).standard_normal(E_N); y = r2.new_rng(*b).standard_normal(E_N)
        cr = abs(float(np.corrcoef(x, y)[0, 1])); mx = max(mx, cr)
        neq += int(np.array_equal(x, y)); nfail += int(not cr < E_CORR_MAX)
    return dict(pairs=len(pairs), max_abs_corr=mx, n_equal=neq, n_corr_fail=nfail)


def component_arrays(w):
    """The seven random components of a world as arrays (relative to the trace start where needed), for the 'same seed, different drive must differ' check (E, second part)."""
    from coast.wls import gm_noise
    return {1: np.asarray(w.tru["ba"])[:, 0], 2: w.boot[:, 0], 3: w.zn, 4: w.vn[:, 0],
            5: np.array(r2.gap_starts_r2(w, 1.0)) - w.tr["t0"], 6: w.st.rng(r2.COMP_BIAS).uniform(0, 2 * np.pi, 6), 7: gm_noise(400, 1.0, 45.0, w.st.rng(r2.COMP_COLOR), dim=2)[:, 0]}


def equal_components(wa, wb):
    """Components (1..7) whose arrays of two worlds are bitwise equal on their common prefix."""
    a, b = component_arrays(wa), component_arrays(wb); eq = []
    for c in a:
        n = min(len(a[c]), len(b[c]))
        if n and np.array_equal(a[c][:n], b[c][:n]):
            eq.append(c)
    return eq


def check_E_components(drv_a, drv_b, seed, *, pool, rcal, t_off, tend=1500.0, ph=None):
    """(E) second part on two real worlds of the same seed: in new mode no component may be bitwise equal; in old mode the IMU stream is (this proves the check can fail)."""
    out = {}
    for mode in ("new", "old"):
        ws = [r2.make_world_r2(d, ph or c2.pick_phone(d), seed, pool=pool, rcal=rcal, tend=tend, t_off=t_off[d], mode=mode) for d in (drv_a, drv_b)]
        out[mode] = equal_components(*ws)
    return out


def run_regress(a):
    ref = json.load(open(ROOT / REGRESS_REF)); pool, rcal, t_off, _ = load_inputs(a.resid_dir, a.rtable)
    drives = ref["drives"]; res = dict(python=platform.python_version(), numpy=np.__version__, ref=REGRESS_REF, checks={}, worlds=[])
    tm = _load_tests_module()
    t0 = time.time()
    # (D)
    allr = c2.list_drives(); bad = [d for d in allr if t_off.get(d) != ref["t_off"].get(d)]
    res["checks"]["D"] = dict(drives=len(allr), bad=bad, **{"pass": not bad and len(allr) == 17})
    print(f"(D) t_off: {len(allr)} drives, {len(bad)} mismatches", flush=True)
    # (E)
    e1 = check_E_generators(drives, [7003, 7004, 7005])             # unregistered seeds: raw generator draws only
    e2 = check_E_components(drives[0], drives[1], 1000, pool=pool, rcal=rcal, t_off=t_off, tend=a.tend)
    ok_e = e1["n_equal"] == 0 and e1["n_corr_fail"] == 0 and e1["pairs"] == 63 and e2["new"] == [] and 1 in e2["old"]
    res["checks"]["E"] = dict(generators=e1, components=e2, **{"pass": ok_e})
    print(f"(E) {e1['pairs']} generator pairs: bitwise-equal {e1['n_equal']}, max |corr| {e1['max_abs_corr']:.4f} (limit {E_CORR_MAX}); components equal across drives: new {e2['new']}, old {e2['old']}", flush=True)
    # per drive A, B, C
    for drv in drives:
        for seed, label in ((ref["fault_seed"], "fault"), (ref["base_seed"], "base")):
            tag = f"{drv}_s{seed}"; print(f"  world {tag} ({label})", flush=True)
            if label == "fault":
                r = regress_world(drv, seed, ref["worlds"][tag], pool=pool, rcal=rcal, t_off=t_off, tend=a.tend)
            else:
                r = regress_world_base(drv, seed, ref["worlds"][tag], pool=pool, rcal=rcal, t_off=t_off, tend=a.tend)
            res["worlds"].append(r)
    for chk in "ABC":
        rows = [w[chk] for w in res["worlds"] if chk in w]
        bad = sum(r["bad"] for r in rows)
        mx = max([r.get("max_diff", r.get("max_rel", 0.0)) for r in rows] or [0.0])
        if chk == "B":
            by = {k: max(r["by"][k] for r in rows) for k in rows[0]["by"]}
            d = dict(worlds=len(rows), cells=sum(r["cells"] for r in rows), fields=sum(r["fields"] for r in rows), bad=bad,
                     layers=dict(exact=dict(tol=0.0, bad=sum(r["bad_exact"] for r in rows)),
                                 tight=dict(tol=B_REL_TOL, max_rel=dict(nis_mean=by["nis_mean"], rv=by["rv"]), bad=sum(r["bad_tight"] for r in rows)),
                                 fork=dict(rtol=B_FORK_RTOL, atol=B_FORK_ATOL, max_rel=dict(err=by["err"], nees=by["nees"]), max_ratio_to_tolerance=max(r["fork_ratio"] for r in rows),
                                           cover_guard=B_COVER_GUARD * B_FORK_RTOL, min_distance_to_cover_bound=min(r["guard_min"] for r in rows), bad=sum(r["bad_fork"] for r in rows))),
                     delay_t_match_all=all(r["delay_t_match"] == r["delay_nfork"] for r in rows if "delay_nfork" in r), bad_cells=[c for r in rows for c in r["bad_cells"]])
            d["pass"] = bad == 0 and d["delay_t_match_all"]
            res["checks"]["B"] = d
            print(f"(B) worlds {len(rows)} cells {d['cells']} fields {d['fields']}; exact bad {d['layers']['exact']['bad']} (tol 0); tight bad {d['layers']['tight']['bad']} (tol {B_REL_TOL:g}; max rel nis_mean {by['nis_mean']:.2e}, rv {by['rv']:.2e}); "
                  f"fork bad {d['layers']['fork']['bad']} (|a-b| <= {B_FORK_RTOL:g}|b|+{B_FORK_ATOL:g}; max rel err {by['err']:.2e}, nees {by['nees']:.2e}; max ratio to tolerance {d['layers']['fork']['max_ratio_to_tolerance']:.3f}; "
                  f"min distance to coverage bound {d['layers']['fork']['min_distance_to_cover_bound']:.2e}, guard {B_COVER_GUARD * B_FORK_RTOL:.0e}); delay t+0.5 matches all {d['delay_t_match_all']}", flush=True)
            continue
        extra = {}
        if chk == "A":
            extra = dict(t_abs_match_all=all(r.get("t_abs_match", r.get("t_abs_nfork", 0)) == r.get("t_abs_nfork", 0) for r in rows))
        res["checks"][chk] = dict(worlds=len(rows), cells=sum(r["cells"] for r in rows), fields=sum(r.get("fields", r.get("updates", 0)) for r in rows), bad=bad, max=mx, tol=0.0 if chk == "A" else C_TOL, **extra,
                                  **{"pass": bad == 0 and all(extra.values())})
        print(f"({chk}) worlds {len(rows)} cells {res['checks'][chk]['cells']} fields {res['checks'][chk]['fields']} bad {bad} max diff {mx:.3e} {extra}", flush=True)
    # (A) biasdrift_late (all regression drives) and (F): the independent implementation (tests/test_r2.py)
    lates = [tm.regress_A_late(drv, c2.pick_phone(drv), 1000, pool=pool, rcal=rcal, t_off=t_off[drv], tend=a.tend) for drv in drives]
    late = dict(cells=sum(r["cells"] for r in lates), fields=sum(r["fields"] for r in lates), bad=sum(r["bad"] for r in lates), max_diff=max(r["max_diff"] for r in lates),
                boundary_ok=all(r["boundary_ok"] for r in lates), drives=len(lates))
    res["checks"]["A_late"] = dict(**late, tol=0.0, **{"pass": late["bad"] == 0 and late["boundary_ok"]})
    print(f"(A) biasdrift_late: drives {late['drives']} cells {late['cells']} fields {late['fields']} bad {late['bad']} max diff {late['max_diff']:.3e} in_eff boundary at 860 s: {late['boundary_ok']}", flush=True)
    fr = []
    for drv in drives:
        r = tm.regress_F(drv, c2.pick_phone(drv), 1000, pool=pool, rcal=rcal, t_off=t_off[drv], tend=a.tend); fr.append(r)
    res["checks"]["F"] = dict(worlds=len(fr), fields=sum(r["fields"] for r in fr), bad=sum(r["bad"] for r in fr), max_diff=max(r["max_diff"] for r in fr), tol=0.0, **{"pass": all(r["bad"] == 0 for r in fr)})
    print(f"(F) worlds {len(fr)} fields {res['checks']['F']['fields']} bad {res['checks']['F']['bad']} max diff {res['checks']['F']['max_diff']:.3e}", flush=True)
    res["all_pass"] = all(c["pass"] for c in res["checks"].values()); res["secs"] = time.time() - t0
    res.update(finished=time.strftime("%Y-%m-%d %H:%M:%S"), manifest_sha=a.manifest_sha, scipy=FRZ.current_env()["scipy"],
               code_sha256={f: FZ.sha256_file(str(ROOT / f)) for f in ("src/coast/r2.py", "scripts/r2_run.py", "scripts/r2_freeze.py", "tests/test_r2.py", REGRESS_REF)},
               tolerances=dict(A=0.0, B_exact=0.0, B_tight=B_REL_TOL, B_fork_rtol=B_FORK_RTOL, B_fork_atol=B_FORK_ATOL, B_cover_guard=B_COVER_GUARD * B_FORK_RTOL, C=C_TOL, E_corr=E_CORR_MAX, F=0.0))
    text = json.dumps(res, indent=1, default=_jd) + "\n"
    Path(a.out).mkdir(parents=True, exist_ok=True); (Path(a.out) / "regress.json").write_text(text)
    if a.result_file:
        Path(a.result_file).write_text(text)
    print("REGRESSION", "PASSED" if res["all_pass"] else "FAILED", f"({res['secs']:.0f}s)", flush=True)
    return 0 if res["all_pass"] else 1


def regress_world_base(drv, seed, ref_world, *, pool, rcal, t_off, tend=1500.0, log=print):
    """Only-baseline world of the regression (seed 1006): base at the five run-1 settings; (A) and (B) only."""
    ph = c2.pick_phone(drv); toff = t_off[drv]; plan = [(c2.fault(), ["cal", "cons", "rstar", "cal_ng", "rstar_ng"])]
    cc = c2.run_world(drv, ph, seed, plan, pool=pool, rcal=rcal, tend=tend, t_off=toff, donor_rule="balanced")
    rr = r2.run_world_r2(drv, ph, seed, plan, pool=pool, rcal=rcal, tend=tend, t_off=toff, mode="old", series=True, nofork_labels=())
    rmap = {f"{c['label']}@{c['setting']}": c for c in rr["cells"]}
    nb = nf = 0; md = 0.0; bad = []
    for c in cc:
        key = f"{c['label']}@{c['setting']}"; dn, dm, nff = compare_A(c, rmap[key], rr["forks"][key]); nb += dn; md = max(md, dm); nf += nff
        if dn:
            bad.append(key)
    out = dict(drive=drv, seed=seed, A=dict(cells=len(cc), fields=nf, bad=nb, max_diff=md, bad_cells=bad))
    rb = []
    for key, refc in ref_world.items():
        r = compare_B(rmap[key], rr["forks"][key], refc); r["key"] = key; rb.append(r)
    out["B"] = b_summary(rb)
    return out


def run_shard(todo, out, mode, *, ident=None, world_fn, log=print):
    """Run the worlds of `todo` [(drive, seed)] one after the other: a world that raises is logged (traceback in <out>/errors/<tag>.txt), writes nothing to worlds/ and does not stop the shard
    (design s10 failure handling); finished worlds are written atomically (write_world).  Returns (n_errors, n_done, (drive, seed, result) of the last finished world)."""
    out = Path(out); (out / "errors").mkdir(parents=True, exist_ok=True)
    t0 = time.time(); nerr = 0; ndone = 0; last = None
    for drv, seed in todo:
        tag = f"{drv}_s{seed}"; clean_tmp(out, tag)
        try:
            res = world_fn(drv, seed)
            write_world(out, drv, seed, mode, res, ident); last = (drv, seed, res)
            (out / "errors" / f"{tag}.txt").unlink(missing_ok=True)                 # a world that was recomputed successfully is no longer a failed one (review O8)
            ndone += 1
            log(f"  world {tag} {res.get('secs_world', 0.0):.0f}s cells {len(res['cells'])}  done {ndone}/{len(todo)} elapsed {time.time() - t0:.0f}s")
        except Exception:
            nerr += 1; tb = traceback.format_exc(); clean_tmp(out, tag)
            (out / "errors" / f"{tag}.txt").write_text(tb); log(f"ERROR {tag}\n{tb}")
    log(f"done: {ndone} worlds, {nerr} errors, wall {time.time() - t0:.0f}s")
    return nerr, ndone, last


# ------------------------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["regress", "smoke", "baseline", "formal"], required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--shard", default="0/1", help="i/N: this process runs the worlds j with j mod N == i of the (drive, seed)-sorted world list")
    ap.add_argument("--seeds", type=int, nargs="+"); ap.add_argument("--drives", type=int, nargs="*", help="index subset of the sorted drive list (smoke / testing)")
    ap.add_argument("--resid-dir", default=str(ROOT / RESID_DIR)); ap.add_argument("--rtable", default=str(ROOT / RTABLE)); ap.add_argument("--tend", type=float, default=1500.0)
    ap.add_argument("--manifest", default=str(ROOT / R2_MANIFEST)); ap.add_argument("--manifest-sha", default="")
    ap.add_argument("--raw"); ap.add_argument("--derived"); ap.add_argument("--status", action="store_true")
    ap.add_argument("--result-file", default="", help="regress mode: also write the machine-readable result here (e.g. research/phase3/stage6/r2_regress_result.json)")
    a = ap.parse_args(argv)
    if a.raw: os.environ["COAST_RAW"] = a.raw
    if a.derived: os.environ["COAST_DERIVED"] = a.derived
    if a.mode == "regress":
        return run_regress(a)
    seeds = tuple(a.seeds) if a.seeds else MODE_SEEDS[a.mode]
    bad = check_seeds(a.mode, seeds)
    if bad:
        sys.exit("REFUSED: " + "; ".join(bad))
    if a.mode in ("formal", "baseline"):
        bad = check_args(a)
        if bad:
            sys.exit("REFUSED: parameters that change the result are not allowed in " + a.mode + " mode: " + "; ".join(bad))
    pool, rcal, t_off, digest = load_inputs(a.resid_dir, a.rtable)
    if a.mode in ("formal", "baseline"):
        if not a.manifest_sha:
            sys.exit("REFUSED: --manifest-sha (the sha256 of the frozen manifest, recorded in PROGRESS.md at the freeze) is required for formal / baseline runs")
        bad = check_freeze(a.manifest, a.manifest_sha, pool_digest=digest)
        if bad:
            sys.exit("REFUSED: freeze manifest does not verify:\n  " + "\n  ".join(bad))
        print("freeze manifest verified", flush=True)
    drives = c2.list_drives()
    if a.drives:
        drives = [drives[i] for i in a.drives]
    worlds = world_list(drives, seeds); si, sn = parse_shard(a.shard); mine = select_shard(worlds, si, sn)
    out = Path(a.out); (out / "worlds").mkdir(parents=True, exist_ok=True); (out / "errors").mkdir(parents=True, exist_ok=True)
    ident = make_ident(a.mode, a.manifest_sha, a.tend, digest, a.rtable, ROOT / TOFF)
    states = {(d, s): world_state(out, f"{d}_s{s}", ident) for d, s in mine}
    stale = {w: st[1] for w, st in states.items() if st[0] == "stale"}
    todo = [w for w, st in states.items() if st[0] == "absent"]
    if a.status:
        print(f"shard {si}/{sn}: {len(mine) - len(todo) - len(stale)} done, {len(todo)} remaining, {len(stale)} stale of {len(mine)} worlds (run total {len(worlds)})")
        for (d, s), why in sorted(stale.items()):
            print(f"  STALE {d}_s{s}: {why}")
        return 2 if stale else 0
    if stale:
        sys.exit(f"REFUSED: {len(stale)} finished world(s) of this shard were produced under a different identity or their files changed; they are neither skipped nor overwritten.  "
                 "Decide whether to clear the old output (or use another --out), then restart:\n  " + "\n  ".join(f"{d}_s{s}: {why}" for (d, s), why in sorted(stale.items())))
    if a.mode in ("formal", "baseline"):
        bad = check_run_config(out, a.mode, seeds)
        if bad:
            sys.exit("REFUSED: " + "; ".join(bad))
    try:
        lock = acquire_lock(out, si, sn)
    except LockError as e:
        sys.exit(f"REFUSED: {e}")
    try:
        try:
            with open(out / "env.txt", "x") as f:
                f.write(f"python {platform.python_version()} numpy {FRZ.current_env()['numpy']} scipy {FRZ.current_env()['scipy']}\nplatform {platform.platform()}\ncpu_count {os.cpu_count()}\n"
                        f"manifest_sha {a.manifest_sha}\nstarted {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        except FileExistsError:
            pass
        print(f"python {platform.python_version()} numpy {FRZ.current_env()['numpy']} mode {a.mode} shard {si}/{sn}: {len(todo)} of {len(mine)} worlds to do", flush=True)
        nerr, ndone, last = run_shard(todo, out, a.mode, ident=ident,
                                      world_fn=lambda d, s: process_world(d, s, a.mode, pool=pool, rcal=rcal, t_off=t_off[d], tend=a.tend))
    finally:
        release_lock(lock)
    ok = True
    if a.mode == "smoke" and last is not None:
        ok = smoke_report(out, *last[:2], last[2])
    return 1 if (nerr or not ok) else 0


if __name__ == "__main__":
    sys.exit(main())
