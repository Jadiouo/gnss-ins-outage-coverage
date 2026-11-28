#!/usr/bin/env python
"""R2 freeze (design s9; modelled on scripts/c5_freeze.py).  NOT executed with --confirmed-by-author until the author confirms.
Writes research/phase3/stage6/R2_FREEZE_MANIFEST.json: sha256 of every file that can change an R2 result (s9 list) plus the digest of the dev-set noise pool, the Python / numpy / scipy
versions, the registered seed sets and the sha256 of the C3 and C5 manifests.  It does NOT commit or tag; it prints the commands.
  python -I scripts/r2_freeze.py                       # dry run: lists the files and their hashes, writes nothing
  python -I scripts/r2_freeze.py --make-regress-ref    # builds research/phase3/stage6/r2_regress_ref.json from the run-1 outputs (READS run 1 only; a reference file, not a freeze)
  python -I scripts/r2_freeze.py --confirmed-by-author # writes the manifest and prints its sha256 (record it in research/phase3/stage4/PROGRESS.md, then git commit + annotated tag r2-freeze)"""
import argparse, glob, json, os, platform, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import scipy
from coast import c3_freeze as FZ

MANIFEST = "research/phase3/stage6/R2_FREEZE_MANIFEST.json"
DESIGN = "research/phase3/stage6/R2_DESIGN.md"
REGRESS_REF = "research/phase3/stage6/r2_regress_ref.json"
RTABLE = "runs/r_est_20261024/R_table.csv"
TOFF = "runs/c2_supp_20261030/toff.json"
FILES = (
    DESIGN,
    "src/coast/r2.py", "src/coast/r2_analysis.py", "scripts/r2_run.py", "scripts/r2_analyze.py", "scripts/r2_freeze.py", "tests/test_r2.py", "tests/test_r2_analysis.py", "tests/conftest.py",
    "pyproject.toml", "src/coast/__init__.py", "src/coast/c2.py", "src/coast/c2_analysis.py", "src/coast/c3_freeze.py", "src/coast/c5_b1.py", "src/coast/delay.py", "src/coast/ekf.py",
    "src/coast/gsdc.py", "src/coast/initialize.py", "src/coast/models.py", "src/coast/paths.py", "src/coast/resamp.py", "src/coast/rtable.py", "src/coast/synth.py", "src/coast/wls.py",
    "scripts/c2_supp_lib.py", "scripts/c2_velnis_lib.py", "scripts/c2_detectors_lib.py", "scripts/c2_detectors_analyze.py", "scripts/c2_run.py",
    TOFF, REGRESS_REF, RTABLE,
    # inputs and specifications read by the analysis (review round 2 N2): run 1's cells (R2_DESIGN s6.4 reproduce / not reproduce), run 1's speed NIS, the output-format contract
    "runs/c2_formal_20261025/merged/results_formal.jsonl", "runs/c2_formal_20261025/merged/results_base.jsonl", "runs/c2_velnis_20261031/out/results.jsonl",
    "research/phase3/stage6/R2_OUTPUT_SCHEMA.md",
)
C3_MANIFEST = "research/phase3/stage4/C3_FREEZE_MANIFEST.json"
C5_MANIFEST = "research/phase3/stage5/C5_FREEZE_MANIFEST.json"
# regression reference (design s8.3): three drives (sorted index 0, 4, 14), the stored fault world seed 1000 and the stored baseline-only world seed 1006 of run 1
REF_DRIVE_IDX = (0, 4, 14)
REF_FAULT_SEED = 1000
REF_BASE_SEED = 1006
C2_MERGED = "runs/c2_formal_20261025/merged"
REF_BASE_CELLS = ("base@cal", "base@cons", "base@rstar", "base@cal_ng", "base@rstar_ng")
REF_FAULT_CELLS = REF_BASE_CELLS + ("biasdrift:16@cal", "biasdrift:16@rstar", "gap:4@cal", "gap:4@rstar", "delay:0.5@cal", "colorR:120@cal", "lever:16@cal", "lever:16@cal_ng",
                                    "offset:16@cal", "rscale:4@cal", "transpose:1@cal", "yaw90:1@cal", "qscale:0.3@cal")
REF_T_CELLS = ("base@cal", "delay:0.5@cal")          # for these two the stored fork column `t` is kept as well (t_abs matching check)


def pool_arrays(d):
    """{'<drive>__<phone>': e_span array} of the dev-set noise pool in directory d (same as scripts/c5_run.pool_arrays)."""
    b = os.path.join(d, "resid_dev_espan.npz")
    if os.path.exists(b):
        z = np.load(b); return {k: z[k] for k in z.files}
    return {os.path.basename(f)[len("resid_dev__"):-len(".npz")]: np.load(f)["e_span"] for f in sorted(glob.glob(os.path.join(d, "resid_dev__*.npz")))}


def current_env():
    return dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def write_manifest(root, out_path, files=FILES, specs=DESIGN, pool_digest="", env=None, seeds=None, c3_sha="", c5_sha="", version="r2-v1"):
    m = dict(version=version, files={rel: FZ.sha256_file(os.path.join(root, rel)) for rel in sorted(files)}, specs=specs, pool_digest=pool_digest, env=env or current_env(),
             seeds=seeds or {}, c3_manifest_sha=c3_sha, c5_manifest_sha=c5_sha,
             note="baseline / formal runs verify every entry, this file's own sha256 (recorded in PROGRESS.md at the freeze), the noise-pool digest, the package versions and the seed sets; "
                  "changes after the freeze -> new manifest + R2_CHANGELOG.md")
    with open(out_path, "w") as f:
        json.dump(m, f, indent=1, sort_keys=True); f.write("\n")
    return FZ.sha256_file(out_path)


def registered_seeds():
    from coast import r2
    return dict(fault=list(r2.FAULT_SEEDS), calib=list(r2.CALIB_SEEDS), valid=list(r2.VALID_SEEDS), r2_tag=r2.R2_TAG)


def _num(v):
    return None if not np.isfinite(v) else float(v)


def make_regress_ref(root=ROOT):
    """Regression reference from the run-1 outputs (design s8.3 (B), (D)).  Reads only runs/c2_formal_20261025/merged; contains no R2 output.
    drives: the three regression drives; worlds[<drive>_s<seed>][<label>@<setting>] = stored n_upd, n_rej, nis_mean (init and bias window), rv, cov{T}, cov_eff{T}, nfork and the fork columns
    err{T}, nees{T}, cov{T} (and `t` for REF_T_CELLS); t_off: the window start of all 17 drives (from the `t_off` column of results_formal.jsonl)."""
    from coast import c2
    drives = c2.list_drives(); sel = [drives[i] for i in REF_DRIVE_IDX]
    merged = Path(root) / C2_MERGED
    want = {REF_FAULT_SEED: set(REF_FAULT_CELLS), REF_BASE_SEED: set(REF_BASE_CELLS)}
    src = {REF_FAULT_SEED: merged / "results_formal.jsonl", REF_BASE_SEED: merged / "results_base.jsonl"}
    t_off = {}; worlds = {}
    for seed, path in src.items():
        with open(path) as f:
            for ln in f:
                if not ln.strip():
                    continue
                c = json.loads(ln)
                if c["setting"] == "all":
                    continue
                t_off.setdefault(c["drive"], c["t_off"])
                if c["seed"] != seed or c["drive"] not in sel or f"{c['label']}@{c['setting']}" not in want[seed]:
                    continue
                key = f"{c['label']}@{c['setting']}"
                z = np.load(merged / c["fork_file"]); cols = [str(x) for x in z["cols"]]; a = z[c["fork_key"]]
                names = [f"{p}{T}" for p in ("err", "nees", "cov") for T in c2.KEEP_T] + (["t"] if key in REF_T_CELLS else [])
                cell = dict(n_upd=c["stats"]["n_upd"], n_rej=c["stats"]["n_rej"], nis_mean_init=c["stats_win"]["init"]["nis_mean"], nis_mean_bias=c["stats_win"]["bias"]["nis_mean"],
                            rv=c["rv"], cov=c["cov"], cov_eff=c["cov_eff"], nfork=c["nfork"], donor=c["donor"], t_off=c["t_off"],
                            cols={n: [_num(v) for v in a[:, cols.index(n)]] for n in names})
                worlds.setdefault(f"{c['drive']}_s{seed}", {})[key] = cell
    ref = dict(source=C2_MERGED + " (results_formal.jsonl, results_base.jsonl, forks/*.npz)", drives=sel, fault_seed=REF_FAULT_SEED, base_seed=REF_BASE_SEED, t_off=t_off, worlds=worlds,
               t_cells=list(REF_T_CELLS))
    return ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--confirmed-by-author", action="store_true"); ap.add_argument("--make-regress-ref", action="store_true")
    ap.add_argument("--resid-dir", default=str(ROOT / "runs/wls_20261024/out2/wls_out"))
    ap.add_argument("--c3-sha", default="ff4fc3d97ee5592ead5eb0babcf54331c0e2f7b3e954b46639e0adb226906b5b")
    ap.add_argument("--c5-sha", default="427187d7261b7bacc608f4bd3d3416b8b2498f678a6657562b46cc6eb6f2561d")
    a = ap.parse_args()
    if a.make_regress_ref:
        ref = make_regress_ref()
        (ROOT / REGRESS_REF).write_text(json.dumps(ref, indent=1, sort_keys=True) + "\n")
        print("wrote", REGRESS_REF, "drives", ref["drives"], "worlds", {k: len(v) for k, v in ref["worlds"].items()}); return
    missing = [f for f in FILES if not (ROOT / f).exists()]
    if not a.confirmed_by_author:
        print("DRY RUN (nothing written). Files that would be hashed:")
        for f in FILES:
            print(" ", f, FZ.sha256_file(str(ROOT / f))[:12] if (ROOT / f).exists() else "MISSING")
        if missing:
            print("missing:", ", ".join(missing))
        return
    if missing:
        sys.exit("missing files: " + ", ".join(missing))
    from coast import c5_b1 as B
    bad = FZ.verify(str(ROOT), str(ROOT / C3_MANIFEST), a.c3_sha) + FZ.verify(str(ROOT), str(ROOT / C5_MANIFEST), a.c5_sha)
    if bad:
        sys.exit("C3 / C5 manifests do not verify: " + "; ".join(bad))
    digest = B.pool_digest(pool_arrays(a.resid_dir))
    sha = write_manifest(str(ROOT), str(ROOT / MANIFEST), pool_digest=digest, seeds=registered_seeds(), c3_sha=a.c3_sha, c5_sha=a.c5_sha)
    print("manifest sha256", sha, "\npool digest", digest, "\nenv", current_env())
    print("next (by hand): record the sha in research/phase3/stage4/PROGRESS.md; git add the files; git commit; git tag -a r2-freeze -m <sha>")


if __name__ == "__main__":
    main()
