"""GSDC 2020 readers: parse raw GnssLog (Accel / Gyro rows) and SPAN NMEA truth directly from the raw dataset,
cache the parsed arrays under derived_dir().  Raw layout: <raw>/training/<drive>/{<phone>_GnssLog.txt, SPAN_<phone>_10Hz.nmea}."""
import datetime as dt
import os
from pathlib import Path

import numpy as np

from .paths import raw_dir, derived_dir

MIN_IMU_ROWS = 1000     # traces with fewer calibrated Accel rows are "no IMU" (e.g. UncalAccel-only)


# ------------------------------------------------------------------ GnssLog
def parse_gnsslog(lines):
    """Iterable of text lines -> (A, G) float arrays [utcTimeMillis, x, y, z] in FILE ORDER (not sorted).
    Only calibrated 'Accel,' / 'Gyro,' rows are used (NOT 'UncalAccel,' / 'UncalGyro,').
    Row: Accel,utcTimeMillis,elapsedRealtimeNanos,x,y,z."""
    A = []; G = []
    for l in lines:
        if l.startswith("Accel,"):
            dst = A
        elif l.startswith("Gyro,"):
            dst = G
        else:
            continue
        q = l.split(",")
        try:
            dst.append((float(q[1]), float(q[3]), float(q[4]), float(q[5])))
        except (ValueError, IndexError):
            continue
    return np.array(A).reshape(-1, 4), np.array(G).reshape(-1, 4)


def parse_gnsslog_uncal(lines):
    """Iterable of text lines -> (A, G, BA, BG): UNCALIBRATED rows only, file order.  A, G = [utcTimeMillis, x, y, z]; BA, BG = [utcTimeMillis, bx, by, bz]
    (the Bias columns of UncalAccel / UncalGyro: the running bias estimate Android would subtract; 0 when the phone does not report one).
    Row: UncalAccel,utcTimeMillis,elapsedRealtimeNanos,x,y,z,bx,by,bz."""
    out = {"UncalAccel,": ([], []), "UncalGyro,": ([], [])}
    for l in lines:
        for key, (v, b) in out.items():
            if l.startswith(key):
                q = l.split(",")
                try:
                    v.append((float(q[1]), float(q[3]), float(q[4]), float(q[5])))
                    b.append((float(q[1]), float(q[6]), float(q[7]), float(q[8])))
                except (ValueError, IndexError):
                    pass
                break
    f = lambda x: np.array(x).reshape(-1, 4)
    return f(out["UncalAccel,"][0]), f(out["UncalGyro,"][0]), f(out["UncalAccel,"][1]), f(out["UncalGyro,"][1])


def imu_quality(A, max_gap=0.25):
    """Per-trace quality flags (PLAN s1): rows, #gaps > max_gap s, longest gap, #non-monotonic steps (on file order), median dt."""
    t = A[:, 0] / 1e3
    if len(t) < 2:
        return dict(n=int(len(t)), n_gaps=0, max_gap=0.0, n_nonmono=0, dt_med=float("nan"))
    d = np.diff(t)
    ts = np.sort(t)
    ds = np.diff(ts)
    return dict(n=int(len(t)), n_gaps=int(np.sum(ds > max_gap)), max_gap=float(ds.max()),
                n_nonmono=int(np.sum(d <= 0)), dt_med=float(np.median(ds)))


def gap_mask(tt, A, max_gap=0.25):
    """Bool mask over grid times tt: True where the nearest raw IMU sample is farther than max_gap (interpolated, untrustworthy)."""
    ts = np.sort(A[:, 0] / 1e3)
    j = np.clip(np.searchsorted(ts, tt), 1, len(ts) - 1)
    return np.minimum(np.abs(tt - ts[j - 1]), np.abs(ts[j] - tt)) > max_gap


# ------------------------------------------------------------------ NMEA
def ddm(s, hemi):
    d = int(float(s) // 100); m = float(s) - d * 100; v = d + m / 60
    return -v if hemi in "SW" else v


def parse_nmea(lines):
    """NMEA lines -> (gga, rmc).  gga rows (epoch s, lat, lon, alt_ellipsoid); rmc rows (epoch s, speed m/s, course deg).
    The date comes from the latest RMC (ddmmyy); GGA before the first RMC is dropped; time-of-day rollover (>12 h backwards) adds one day."""
    gga = []; rmc = []; cur = None; prev = None
    for l in lines:
        p = l.split(",")
        try:
            if p[0].endswith("RMC") and len(p) > 9 and p[9]:
                cur = dt.datetime(2000 + int(p[9][4:6]), int(p[9][2:4]), int(p[9][0:2]), tzinfo=dt.timezone.utc).timestamp()
            if cur is None:
                continue
            if p[0].endswith("GGA") and p[6] in ("1", "2", "4", "5", "7") and p[2]:
                s = int(p[1][:2]) * 3600 + int(p[1][2:4]) * 60 + float(p[1][4:])
                if prev is not None and s < prev - 43200:
                    cur += 86400
                prev = s
                gga.append((cur + s, ddm(p[2], p[3]), ddm(p[4], p[5]), float(p[9]) + (float(p[11]) if p[11] else 0)))
            elif p[0].endswith("RMC") and p[2] == "A" and p[7]:
                s = int(p[1][:2]) * 3600 + int(p[1][2:4]) * 60 + float(p[1][4:])
                if prev is not None and s < prev - 43200:
                    cur += 86400
                prev = s
                rmc.append((cur + s, float(p[7]) * 0.514444, float(p[8]) if p[8] else np.nan))
        except Exception:
            pass
    return np.array(gga).reshape(-1, 4), np.array(rmc).reshape(-1, 3)


# ------------------------------------------------------------------ trace discovery + cached loading
def _paths(drv, ph, raw=None):
    raw = Path(raw) if raw else raw_dir()
    d = raw / "training" / drv
    return d / f"{ph}_GnssLog.txt", d / f"SPAN_{ph}_10Hz.nmea"


def _cache_ok(cache, src):
    """cache valid iff it exists and records the byte size of its source."""
    if not cache.exists():
        return False
    try:
        z = np.load(cache)
        return int(z["src_size"]) == os.path.getsize(src)
    except Exception:
        return False


def load_imu(drv, ph, raw=None, derived=None):
    """Return (A, G) for a trace, parsing the raw GnssLog once and caching to <derived>/<drv>__<ph>_GnssLog.npz."""
    log, _ = _paths(drv, ph, raw)
    derived = Path(derived) if derived else derived_dir()
    cache = derived / f"{drv}__{ph}_GnssLog.npz"
    if _cache_ok(cache, log):
        z = np.load(cache)
        return z["A"], z["G"]
    with open(log, errors="ignore") as f:
        A, G = parse_gnsslog(f)
    derived.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_name(cache.stem + f".{os.getpid()}.tmp.npz")
    np.savez(tmp, A=A, G=G, src_size=os.path.getsize(log))
    os.replace(tmp, cache)
    return A, G


def load_imu_uncal(drv, ph, raw=None, derived=None):
    """(A, G, BA, BG) of the UncalAccel / UncalGyro rows of a trace (see parse_gnsslog_uncal), cached to <derived>/<drv>__<ph>_GnssLogUncal.npz."""
    log, _ = _paths(drv, ph, raw)
    derived = Path(derived) if derived else derived_dir()
    cache = derived / f"{drv}__{ph}_GnssLogUncal.npz"
    if _cache_ok(cache, log):
        z = np.load(cache)
        return z["A"], z["G"], z["BA"], z["BG"]
    with open(log, errors="ignore") as f:
        A, G, BA, BG = parse_gnsslog_uncal(f)
    derived.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_name(cache.stem + f".{os.getpid()}.tmp.npz")
    np.savez(tmp, A=A, G=G, BA=BA, BG=BG, src_size=os.path.getsize(log))
    os.replace(tmp, cache)
    return A, G, BA, BG


def parse_gnsslog_fix(lines, provider="GPS"):
    """'Fix,<provider>,lat,lon,alt,speed,acc,bearing,unixMs,...' rows -> array (n, 6) [unix s, lat, lon, alt, speed, bearing], file order."""
    out = []
    key = f"Fix,{provider},"
    for l in lines:
        if l.startswith(key):
            q = l.split(",")
            try:
                out.append((float(q[8]) / 1e3, float(q[2]), float(q[3]), float(q[4]), float(q[5]), float(q[7])))
            except (ValueError, IndexError):
                pass
    return np.array(out).reshape(-1, 6)


def load_span(drv, ph, raw=None, derived=None):
    """SPAN 10 Hz truth GGA rows (epoch s, lat, lon, alt), cached to <derived>/<drv>__SPAN_<ph>_10Hz.npz."""
    _, nm = _paths(drv, ph, raw)
    derived = Path(derived) if derived else derived_dir()
    cache = derived / f"{drv}__SPAN_{ph}_10Hz.npz"
    if _cache_ok(cache, nm):
        return np.load(cache)["gga"]
    with open(nm, errors="ignore") as f:
        gga, _ = parse_nmea(f)
    derived.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_name(cache.stem + f".{os.getpid()}.tmp.npz")
    np.savez(tmp, gga=gga, src_size=os.path.getsize(nm))
    os.replace(tmp, cache)
    return gga


def list_traces(raw=None, derived=None, require_truth=True):
    """All (drive, phone) with >= MIN_IMU_ROWS calibrated Accel rows (and a SPAN 10 Hz file), sorted.  Parses/caches IMU as needed."""
    raw = Path(raw) if raw else raw_dir()
    out = []
    for log in sorted((raw / "training").glob("*/*_GnssLog.txt")):
        drv = log.parent.name
        ph = log.name[: -len("_GnssLog.txt")]
        if require_truth and not (log.parent / f"SPAN_{ph}_10Hz.nmea").exists():
            continue
        A, _ = load_imu(drv, ph, raw, derived)
        if A.ndim == 2 and len(A) > MIN_IMU_ROWS:
            out.append((drv, ph))
    return out
