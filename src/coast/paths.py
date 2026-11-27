"""Data locations.  No absolute paths: everything hangs off COAST_DATA (default: <project>/data)."""
import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def data_root() -> Path:
    return Path(os.environ.get("COAST_DATA", PROJECT_ROOT / "data"))


def raw_dir() -> Path:
    """Directory that contains training/<drive>/<phone>_GnssLog.txt etc.
    Override with COAST_RAW (e.g. a read-only Kaggle input mount)."""
    if os.environ.get("COAST_RAW"):
        return Path(os.environ["COAST_RAW"])
    return data_root() / "gsdc2020"


def derived_dir() -> Path:
    """Cache directory for parsed IMU / truth arrays (default <COAST_DATA>/derived/gsdc2020)."""
    if os.environ.get("COAST_DERIVED"):
        return Path(os.environ["COAST_DERIVED"])
    return data_root() / "derived" / "gsdc2020"
