"""Synthetic phone IMU from a smoothed truth trajectory (WHITE_P2/P3 synthetic world).
Convention: R maps body -> nav (ENU).  Rm maps body -> vehicle frame (x fwd, y left, z up); Rz(th) maps vehicle -> nav.
Specific force in body: f_b = Rm^T R_nv^T (a_n + g e_z);  gyro: w_b = Rm^T [0,0,thd]."""
import numpy as np
from scipy.interpolate import make_smoothing_spline
from scipy.ndimage import uniform_filter1d

from .ekf import Rx, Ry, Rz, enu
from .gsdc import load_imu, load_span

OM = 7.2921159e-5
FS_HI = 200.0

# phone mounts: body -> vehicle rotation
MOUNTS = {}


def _mk():
    # portrait dashboard mount: phone y up (= vehicle z), phone z = backward (-x_v), phone x = -y_v; plus 6 deg screen-back tilt about phone x
    Rm = np.c_[[0, -1, 0], [0, 0, 1], [-1, 0, 0]].astype(float)
    MOUNTS["portrait"] = Rm @ Rx(np.radians(6))
    MOUNTS["tilted"] = Rx(np.radians(35)) @ Ry(np.radians(12)) @ Rz(np.radians(-20))


_mk()


class Truth(dict):
    """dict(t0, t1, sp=[spline_E, spline_N], lat) -- kept dict-compatible with the original code."""


def truth_from_arrays(T, Pt, t0, t1, lat_rad=0.0, lam=1.0):
    """Smoothing-spline truth from time T (s, any order) and ENU positions Pt (n,3), restricted to [t0-5, t1+5]."""
    T = np.asarray(T, float); Pt = np.asarray(Pt, float)
    # strictly increasing time (drops non-monotonic / duplicate stamps); identical to diff>0 on monotone data
    ok = np.r_[True, T[1:] > np.maximum.accumulate(T)[:-1]]
    T = T[ok]; Pt = Pt[ok]
    m = (T >= t0 - 5) & (T <= t1 + 5)
    T = T[m]; Pt = Pt[m]
    sp = [make_smoothing_spline(T, Pt[:, k], lam=lam) for k in (0, 1)]
    return Truth(t0=t0, t1=t1, sp=sp, lat=lat_rad)


def load_truth(drv, ph, lam=1.0, raw=None, derived=None):
    """Truth for a real trace: IMU time span from the GnssLog, positions from SPAN 10 Hz (cached parse)."""
    A, _ = load_imu(drv, ph, raw, derived)
    t0 = A[:, 0].min() / 1e3; t1 = A[:, 0].max() / 1e3
    gt = load_span(drv, ph, raw, derived)
    o = gt[0, 1:4]
    Pt = enu(gt[:, 1], gt[:, 2], gt[:, 3], o)
    return truth_from_arrays(gt[:, 0], Pt, t0, t1, np.radians(o[0]), lam)


def traj(tr, t):
    """(p, v, a) at times t, ENU, z=0."""
    p = np.c_[[tr["sp"][k](t) for k in (0, 1)]].T
    v = np.c_[[tr["sp"][k].derivative(1)(t) for k in (0, 1)]].T
    a = np.c_[[tr["sp"][k].derivative(2)(t) for k in (0, 1)]].T
    z = np.zeros(len(t))
    return np.c_[p, z], np.c_[v, z], np.c_[a, z]


def heading(v, fs, v_min=1.5):
    """Heading th(t) (unwrapped, 0.5 s smoothed) and yaw rate.  Where speed <= v_min the heading is undefined
    (atan2(0,0)): it is HELD at the nearest moving value (np.interp edge behaviour), so a stop never produces a jump.
    A trace that never exceeds v_min returns th=0, thd=0."""
    sp = np.hypot(v[:, 0], v[:, 1]); th = np.arctan2(v[:, 1], v[:, 0]); ok = sp > v_min
    if not ok.any():
        return np.zeros(len(th)), np.zeros(len(th))
    idx = np.arange(len(th))
    th = np.unwrap(np.interp(idx, idx[ok], th[ok]))
    th = uniform_filter1d(th, int(0.5 * fs) | 1)
    return th, np.gradient(th, 1 / fs)


def mount_matrix(mount):
    if isinstance(mount, str):
        return MOUNTS[mount]
    return Rx(np.radians(mount[0])) @ Ry(np.radians(mount[1])) @ Rz(np.radians(mount[2]))


GENERAL_RPY = (20.0, -35.0, 70.0)      # deg: asymmetric "general attitude" mount (roll, pitch, yaw), R0 != R0^T
MOUNT_KINDS = ("general", "cupholder")


def resolve_mount(spec, key=""):
    """Concrete mount (roll, pitch, yaw in deg, composed Rx Ry Rz) for a mount spec; deterministic in (spec, key).
    "asym": per run (key = 'drive/phone/seed') choose "general" or "cupholder" by crc32(key), so the choice is reproducible.
    "general": roll/pitch/yaw = 20/-35/70.  "cupholder": phone lying flat in a cup holder: arbitrary yaw (uniform, from crc32(key))
    and a small seeded tilt (|roll|,|pitch| in 1.5-4 deg; the holder is never perfectly level -- exactly level gives R0 = I = R0^T,
    which would again hide a transposition).  Anything else (named mount / tuple) is returned unchanged."""
    import zlib
    if spec == "asym":
        spec = MOUNT_KINDS[zlib.crc32(("kind/" + key).encode()) % 2]
    if spec == "general":
        return GENERAL_RPY
    if spec == "cupholder":
        rng = np.random.default_rng(zlib.crc32(("cup/" + key).encode()))
        sgn = rng.choice([-1.0, 1.0], 2)
        return (float(sgn[0] * rng.uniform(1.5, 4.0)), float(sgn[1] * rng.uniform(1.5, 4.0)), float(rng.uniform(-180.0, 180.0)))
    return spec


def synth_imu(tr, seed, qm=1.0, g=9.79, earth=False, mount="portrait", ba0sd=0.1, bg0sd=np.radians(0.5)):
    """A, G arrays [t_ms, x, y, z] at FS_HI Hz plus truth dict(Rm, ba, bg, th, t).  Noise densities = EKF baseline * qm."""
    rng = np.random.default_rng(seed)
    t = np.arange(tr["t0"], tr["t1"], 1 / FS_HI); p, v, a = traj(tr, t); th, thd = heading(v, FS_HI)
    Rm = mount_matrix(mount)
    c, s = np.cos(th), np.sin(th)
    fn = a + np.array([0, 0, g])
    fv = np.c_[c * fn[:, 0] + s * fn[:, 1], -s * fn[:, 0] + c * fn[:, 1], fn[:, 2]]   # R_nv^T f_n
    fb = fv @ Rm                                                                        # Rm^T f_v (row vectors)
    wb = np.outer(thd, Rm[2, :])                                                        # Rm^T [0,0,thd]
    if earth:
        lat = tr["lat"]; Om_n = np.array([0, OM * np.cos(lat), OM * np.sin(lat)])
        Om_v = np.c_[c * Om_n[0] + s * Om_n[1], -s * Om_n[0] + c * Om_n[1], np.full(len(t), Om_n[2])]
        wb = wb + Om_v @ Rm
    qa, qg, qba, qbg = 3e-2 * qm, 1.5e-3 * qm, 2e-3 * qm, 2e-5 * qm
    dt = 1 / FS_HI; n = len(t)
    ba = ba0sd * rng.standard_normal(3) + np.cumsum(qba * np.sqrt(dt) * rng.standard_normal((n, 3)), 0)
    bg = bg0sd * rng.standard_normal(3) + np.cumsum(qbg * np.sqrt(dt) * rng.standard_normal((n, 3)), 0)
    fm = fb + ba + qa / np.sqrt(dt) * rng.standard_normal((n, 3))
    wm = wb + bg + qg / np.sqrt(dt) * rng.standard_normal((n, 3))
    A = np.c_[t * 1e3, fm]; G = np.c_[t * 1e3, wm]
    return A, G, dict(Rm=Rm, ba=ba, bg=bg, th=th, t=t)
