"""C3 freeze mechanism (review round 1, ruling 5).  The manifest lists the SHA-256 of every file that can change a confirmation-set result; the formal run refuses to start unless
every listed file matches AND the manifest file itself has the SHA-256 that was recorded in PROGRESS.md when the design was frozen.  Changes after the freeze go to
research/phase3/stage4/C3_CHANGELOG.md (bug fixes only) and require a new manifest, whose new hash is recorded next to the old one.
Paths are relative to the project root (/kaggle/working/code inside the kernel)."""
import hashlib
import json
import os

MANIFEST = "research/phase3/stage4/C3_FREEZE_MANIFEST.json"
CHANGELOG = "research/phase3/stage4/C3_CHANGELOG.md"
SPECS_CONF = "runs/c3_dev_20261025/specs_conf.json"
FREEZE_FILES = (
    "research/phase3/stage4/C3_DESIGN.md",
    "src/coast/__init__.py", "src/coast/c3.py", "src/coast/c3_analysis.py", "src/coast/c3_freeze.py", "src/coast/delay.py", "src/coast/ekf.py", "src/coast/gsdc.py",
    "src/coast/initialize.py", "src/coast/models.py", "src/coast/paths.py", "src/coast/resamp.py", "src/coast/rtable.py", "src/coast/synth.py", "src/coast/wls.py",
    "scripts/c3_run.py", "scripts/c3_specs.py", "scripts/c3_build_kernel.py", "scripts/c3_analyze_conf.py", "scripts/g0bc_lib.py", "scripts/g0c_audit_lib.py",
    "runs/r_est_20261024/R_table.csv", "runs/r_est_20261024/R_lodo_conf.csv", SPECS_CONF,
)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def make_manifest(root, out_path=None, files=FREEZE_FILES, version="v2.2-draft", specs_rel=SPECS_CONF):
    """Write the manifest (sorted, one entry per file).  Returns its SHA-256."""
    files = tuple(dict.fromkeys((*files, specs_rel)))
    m = dict(version=version, files={rel: sha256_file(os.path.join(root, rel)) for rel in files}, specs=specs_rel,
             note="formal confirmation run verifies every entry and this file's own sha256; changes after the freeze -> C3_CHANGELOG.md + a new manifest")
    out_path = out_path or os.path.join(root, MANIFEST)
    with open(out_path, "w") as f:
        json.dump(m, f, indent=1, sort_keys=True); f.write("\n")
    return sha256_file(out_path)


def verify(root, manifest_path, expected_manifest_sha, specs_path=None):
    """List of problems (empty = verified).  Checks: manifest sha, every file's sha, and (if given) the specs file actually used against the manifest's specs entry."""
    bad = []
    if not os.path.exists(manifest_path):
        return [f"manifest missing: {manifest_path}"]
    if sha256_file(manifest_path) != expected_manifest_sha:
        bad.append("manifest sha256 differs from the recorded one")
    m = json.load(open(manifest_path))
    for rel, sha in m["files"].items():
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            bad.append(f"missing: {rel}")
        elif sha256_file(p) != sha:
            bad.append(f"changed: {rel}")
    if specs_path is not None:
        want = m["files"].get(m["specs"])
        if want is None or sha256_file(specs_path) != want:
            bad.append(f"specs file differs from the frozen {m['specs']}")
    return bad
