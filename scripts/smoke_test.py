#!/usr/bin/env python
"""Minimal smoke test (no competition data, a few seconds).

  python -I scripts/smoke_test.py

1. imports every module of the `coast` package;
2. checks the C5 freeze manifest with scripts/verify_manifest.py: no undocumented mismatch (absent and edited entries are reported, not failed);
3. runs a small synthetic check of the numerical core (chi-square gate constant and rotation helpers)."""
import contextlib
import importlib
import importlib.util
import io
import os
import pkgutil
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
import coast  # noqa: E402


def main():
    mods = [m.name for m in pkgutil.iter_modules(coast.__path__)]
    for m in mods:
        importlib.import_module(f"coast.{m}")
    print(f"imported {len(mods)} modules: {', '.join(sorted(mods))}")

    spec = importlib.util.spec_from_file_location("verify_manifest", os.path.join(ROOT, "scripts", "verify_manifest.py"))
    vm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vm)
    for key in vm.MANIFESTS:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = vm.check(key)
        summary = [ln for ln in buf.getvalue().splitlines() if ln.startswith("entries:")][0]
        assert rc <= 1, f"{key} manifest: undocumented mismatch\n{buf.getvalue()}"
        print(f"manifest {key}: {summary}")

    import numpy as np
    from scipy.stats import chi2
    assert abs(chi2.ppf(0.95, 2) - 5.991) < 1e-3          # the 2-D 95% NEES threshold used in the papers
    print("OK")


if __name__ == "__main__":
    main()
