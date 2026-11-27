#!/usr/bin/env python
"""Build a self-contained Kaggle CPU kernel: the code (src/coast, tests, scripts/g0.py, pyproject.toml) is embedded in kernel.py as a
base64 tar.gz, so the kernel runs exactly the code that is in this repo (its sha256 is printed in the kernel log).
  python scripts/build_kernel.py runs/g0_20261024 [--seeds 4 --every 10 --workers 4]
  python scripts/build_kernel.py runs/g0_x_mounts/a --slug coast-g0-mounts-a --mount asym --init-sd 20
  python scripts/build_kernel.py runs/g0_x_mounts/mut --slug coast-g0-mounts-mut --mount asym --init-sd 20 --seeds 2 --traces <5 substrings> --mutate-transpose
--mutate-transpose patches ONLY the tarball copy of src/coast/initialize.py (np.vstack -> np.c_, the original bug); the repo is untouched."""
import argparse, base64, hashlib, io, json, tarfile, textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SLUG = "coast-g0-synthetic-gate"      # default; override with --slug
USER = "YOUR_KAGGLE_USERNAME"
DATASET = "google/android-smartphones-high-accuracy-datasets"

KERNEL = '''\
import base64, glob, hashlib, io, os, platform, subprocess, sys, tarfile, time
BLOB = """
{blob}
"""
WORK = "/kaggle/working"
CODE = os.path.join(WORK, "code")
raw = base64.b64decode("".join(BLOB.split()))
print("code tarball sha256", hashlib.sha256(raw).hexdigest(), "bytes", len(raw), flush=True)
os.makedirs(CODE, exist_ok=True)
tarfile.open(fileobj=io.BytesIO(raw)).extractall(CODE)
print("python", platform.python_version(), "cpus", os.cpu_count(), flush=True)
# locate the mounted dataset: the directory that contains training/<drive>/*_GnssLog.txt
hits = glob.glob("/kaggle/input/**/training/*/*_GnssLog.txt", recursive=True)
assert hits, "dataset not mounted"
RAW = os.path.dirname(os.path.dirname(os.path.dirname(hits[0])))
print("raw root", RAW, "gnsslogs", len(hits), flush=True)
env = dict(os.environ, COAST_RAW=RAW, COAST_DERIVED="/tmp/coast_derived", PYTHONPATH=os.path.join(CODE, "src"))
t = time.time()
r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests"], cwd=CODE, env=env, capture_output=True, text=True)
open(os.path.join(WORK, "pytest.txt"), "w").write(r.stdout + r.stderr)
print("pytest exit", r.returncode, "%.0fs" % (time.time() - t)); print(r.stdout[-600:], flush=True)
t = time.time()
r = subprocess.run([sys.executable, os.path.join(CODE, "scripts", "g0.py"), "--out", os.path.join(WORK, "g0_out"),
                    "--workers", "{workers}", "--seeds", "{seeds}", "--every", "{every}", "--mount", "{mount}", "--init-sd", "{init_sd}"] + {traces}, cwd=CODE, env=env)
print("g0 exit", r.returncode, "wall %.0fs" % (time.time() - t), flush=True)
'''


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--seeds", type=int, default=4); ap.add_argument("--every", type=float, default=10.0); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--slug", default=SLUG); ap.add_argument("--mount", default="portrait"); ap.add_argument("--init-sd", type=float, default=15.0)
    ap.add_argument("--traces", nargs="*", default=[]); ap.add_argument("--mutate-transpose", action="store_true")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        def filt(ti):
            ti.uid = ti.gid = 0; ti.uname = ti.gname = ""; ti.mtime = 0
            return None if "__pycache__" in ti.name or ti.name.endswith(".pyc") else ti
        for rel in ["pyproject.toml", "src", "tests", "scripts/g0.py"]:
            tf.add(ROOT / rel, arcname=rel, filter=filt)
        if a.mutate_transpose:      # replace the tarball member, never the repo file
            src = (ROOT / "src/coast/initialize.py").read_text()
            assert src.count("return np.vstack([xb, yb, zb])") == 1
            data = src.replace("return np.vstack([xb, yb, zb])", "return np.c_[xb, yb, zb]").encode()
            tf2 = tarfile.TarInfo("src/coast/initialize.py"); tf2.size = len(data)
            # tarfile keeps both members; the later one wins on extraction
            tf.addfile(tf2, io.BytesIO(data))
    raw = buf.getvalue()
    blob = "\n".join(textwrap.wrap(base64.b64encode(raw).decode(), 100))
    (out / "kernel.py").write_text(KERNEL.format(blob=blob, workers=a.workers, seeds=a.seeds, every=a.every, mount=a.mount, init_sd=a.init_sd, traces=repr(['--traces'] + a.traces if a.traces else [])))
    meta = dict(id=f"{USER}/{a.slug}", title=a.slug, code_file="kernel.py", language="python", kernel_type="script", is_private=True,
                enable_gpu=False, enable_tpu=False, enable_internet=False, dataset_sources=[DATASET], competition_sources=[], kernel_sources=[], model_sources=[])
    (out / "kernel-metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("tarball sha256", hashlib.sha256(raw).hexdigest(), len(raw), "bytes")


if __name__ == "__main__":
    main()
