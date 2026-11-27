#!/usr/bin/env python
"""C5 stage-1 freeze (NOT executed until the author confirms).  Writes research/phase3/stage5/C5_FREEZE_MANIFEST.json: sha256 of every file that can change a stage-1 result
(unlike C3's manifest this list also contains src/coast/c2.py and c2_analysis.py, which C3 does not protect) plus the digest of the dev-set noise pool the kernel uses.
It does NOT commit or tag; it prints the commands.  Without --confirmed-by-author it only checks that every file exists and shows what would be hashed.
  python -I scripts/c5_freeze.py                       # dry run
  python -I scripts/c5_freeze.py --make-regress-ref    # builds research/phase3/stage5/c5_regress_ref.json from the frozen C2 outputs (a reference file, not a freeze)
  python -I scripts/c5_freeze.py --confirmed-by-author  # writes the manifest and prints its sha256 (record it in PROGRESS.md, then git commit + annotated tag)"""
import argparse, json, os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from coast import c3_freeze as FZ

MANIFEST = "research/phase3/stage5/C5_FREEZE_MANIFEST.json"
DESIGN = "research/phase3/stage5/C5_DESIGN.md"
REGRESS_REF = "research/phase3/stage5/c5_regress_ref.json"
RTABLE = "runs/r_est_20261024/R_table.csv"
FILES = (
    DESIGN, REGRESS_REF, "pyproject.toml",
    "src/coast/__init__.py", "src/coast/c2.py", "src/coast/c2_analysis.py", "src/coast/c3_freeze.py", "src/coast/c5_b1.py", "src/coast/c5_analysis.py", "src/coast/delay.py", "src/coast/ekf.py",
    "src/coast/gsdc.py", "src/coast/initialize.py", "src/coast/models.py", "src/coast/paths.py", "src/coast/resamp.py", "src/coast/rtable.py", "src/coast/synth.py", "src/coast/wls.py",
    "scripts/c5_run.py", "scripts/c5_build_kernel.py", "scripts/c5_analyze.py", "scripts/c5_freeze.py", "tests/conftest.py", "tests/test_c5_b1.py", RTABLE,
)
COMPARE_DRIVES = 3          # sorted first three drives, seed of the stored baseline-only world used for the regression
REF_SEED = 1006
C2_MERGED = "runs/c2_formal_20261025/merged"


def write_manifest(root, out_path, files=FILES, specs=DESIGN, pool_digest="", version="c5-stage1-v1"):
    m = dict(version=version, files={rel: FZ.sha256_file(os.path.join(root, rel)) for rel in sorted(files)}, specs=specs, pool_digest=pool_digest,
             note="stage-1 formal runs verify every entry, this file's own sha256 (recorded in PROGRESS.md at the freeze) and the noise-pool digest; changes after the freeze -> new manifest + changelog")
    with open(out_path, "w") as f:
        json.dump(m, f, indent=1, sort_keys=True); f.write("\n")
    return FZ.sha256_file(out_path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--confirmed-by-author", action="store_true"); ap.add_argument("--make-regress-ref", action="store_true")
    ap.add_argument("--resid-dir", default=str(ROOT / "runs/wls_20261024/out2/wls_out"))
    a = ap.parse_args()
    if a.make_regress_ref:
        from coast import c2, c5_b1 as B
        drives = c2.list_drives()[:COMPARE_DRIVES]
        ref = B.make_regress_ref(ROOT / C2_MERGED / "results_base.jsonl", ROOT / C2_MERGED / "forks", drives, REF_SEED)
        (ROOT / REGRESS_REF).write_text(json.dumps(ref, indent=1, sort_keys=True) + "\n"); print("wrote", REGRESS_REF, "drives", drives); return
    missing = [f for f in FILES if not (ROOT / f).exists()]
    if missing:
        sys.exit("missing files: " + ", ".join(missing))
    if not a.confirmed_by_author:
        print("DRY RUN (nothing written). Files that would be hashed:"); [print(" ", f, FZ.sha256_file(str(ROOT / f))[:12]) for f in FILES]; return
    sys.path.insert(0, str(ROOT / "scripts"))
    import numpy as np
    from coast import c5_b1 as B
    import c5_run
    digest = B.pool_digest(c5_run.pool_arrays(a.resid_dir))
    sha = write_manifest(str(ROOT), str(ROOT / MANIFEST), pool_digest=digest)
    print("manifest sha256", sha, "\npool digest", digest)
    print("next (by hand): record the sha in research/phase3/stage4/PROGRESS.md; git add the files; git commit; git tag -a c5-stage1-freeze -m <sha>")


if __name__ == "__main__":
    main()
