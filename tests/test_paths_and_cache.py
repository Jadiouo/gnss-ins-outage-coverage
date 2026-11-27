"""Paths come from COAST_DATA only; raw GnssLog / SPAN parsing and the derived cache."""
import numpy as np

from coast import gsdc, paths


def test_data_root_env(monkeypatch, tmp_path):
    monkeypatch.delenv("COAST_RAW", raising=False); monkeypatch.delenv("COAST_DERIVED", raising=False)
    monkeypatch.setenv("COAST_DATA", str(tmp_path))
    assert paths.data_root() == tmp_path
    assert paths.raw_dir() == tmp_path / "gsdc2020"
    assert paths.derived_dir() == tmp_path / "derived" / "gsdc2020"


def test_default_data_root_is_project_data(monkeypatch):
    monkeypatch.delenv("COAST_DATA", raising=False)
    assert paths.data_root() == paths.PROJECT_ROOT / "data"


def test_no_hardcoded_absolute_paths_in_source():
    import re, pathlib
    for f in pathlib.Path(paths.__file__).parent.glob("*.py"):
        assert not re.search(r"['\"]/(home|tmp|Users|kaggle)/", f.read_text()), f


def test_list_traces_and_cache(tmp_path, monkeypatch):
    raw = tmp_path / "raw"; d = raw / "training" / "2020-01-01-US-X-1"; d.mkdir(parents=True)
    rows = []
    for i in range(1500):
        t = 1600000000000 + i * 5
        rows.append(f"Accel,{t},{i},0.1,0.2,9.8\n"); rows.append(f"Gyro,{t},{i},0.0,0.0,0.01\n")
    (d / "PhoneA_GnssLog.txt").write_text("# hdr\n" + "".join(rows))
    (d / "SPAN_PhoneA_10Hz.nmea").write_text("$GPRMC,000000.00,A,3722.0000,N,12203.0000,W,0,0,010120,,,A*00\n")
    (d / "PhoneB_GnssLog.txt").write_text("UncalAccel,1,2,3,4,5\n")              # no calibrated IMU
    (d / "SPAN_PhoneB_10Hz.nmea").write_text("")
    der = tmp_path / "derived"
    assert gsdc.list_traces(raw, der) == [("2020-01-01-US-X-1", "PhoneA")]
    z = np.load(der / "2020-01-01-US-X-1__PhoneA_GnssLog.npz")
    assert z["A"].shape == (1500, 4) and z["G"].shape == (1500, 4)
    A, G = gsdc.load_imu("2020-01-01-US-X-1", "PhoneA", raw, der)              # second call served from cache
    assert A.shape == (1500, 4) and A[0, 3] == 9.8
