"""HRES archive, offline: the open-data mirror is faked (index files and messages built
here; ``decode`` reads them), as in test_adapter_ecmwf_open.py."""
import json

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import hres_archive as H
from forkairos.adapters import ecmwf_open as E

UNITS = {"2t": "K", "2d": "K", "10u": "m s**-1", "10v": "m s**-1", "sp": "Pa", "tp": "m",
         "ssrd": "J m**-2", "strd": "J m**-2"}
NOW = pd.Timestamp("2026-12-10 19:00")      # the 12z run of the 10th not yet (latency 8 h)


class Mirror:
    """Serves runs of the 0.25 degree layout; ``absent`` runs and ``broken`` (run, step) fail."""

    def __init__(self, absent=(), broken=()):
        self.absent, self.broken, self.calls = set(absent), set(broken), []

    def __call__(self, path, byte_range=None):
        self.calls.append(path)
        name = path.rsplit("/", 1)[1].rsplit(".", 1)[0]
        stem, step = name.split("-")[0], int(name.split("-")[1][:-1])
        run = pd.Timestamp(stem[:8] + " " + stem[8:10] + ":00")
        if "/ifs/" not in path or run in self.absent:
            raise FileNotFoundError(path)
        if (run, step) in self.broken:
            raise RuntimeError("connection reset")
        blob, index = b"", []
        for p in UNITS:
            v = {"tp": 0.001 * step, "ssrd": 3.6e5 * step}.get(p, 270.0 + step)
            msg = json.dumps({"units": UNITS[p], "value": v}).encode()
            index.append({"date": run.strftime("%Y%m%d"), "time": run.strftime("%H00"), "step": str(step),
                          "param": p, "levtype": "sfc", "_offset": len(blob), "_length": len(msg)})
            blob += msg
        if path.endswith(".index"):
            return "\n".join(json.dumps(e) for e in index).encode()
        a, b = byte_range
        return blob[a:b + 1]


def fake_decode(raw, rows, cols):
    m = json.loads(raw)
    return {"units": m["units"]}, np.full((len(rows), len(cols)), m["value"], dtype="float64")


@pytest.fixture
def cfg(tmp_path, monkeypatch):
    monkeypatch.setattr(E, "decode", fake_decode)
    c = H.Config(name="yeso", bbox=[-70.3, -33.8, -69.8, -33.4], root=str(tmp_path / "arch"),
                 max_step=12, variables=["tas", "pr", "rsds"])
    c.check()
    return c


def test_runs_steps_and_estimate(cfg):
    runs = H.expected_runs(cfg, "2026-12-09", now=NOW)
    assert [str(r) for r in runs] == ["2026-12-09 00:00:00", "2026-12-09 12:00:00", "2026-12-10 00:00:00"]
    assert cfg.steps(0) == [0, 3, 6, 9, 12] and H.STEPS_00_12[-1] == 360 and 147 not in H.STEPS_00_12
    e = H.estimate(H.Config(name="d", bbox=[-70.5, -34.0, -69.5, -33.0], root=".", resolution="0p1",
                            max_step=144, variables=list(E.DEFAULT)), days=365)
    assert e["cells"] == 11 * 11 and e["steps_per_run"] == {0: 49, 12: 49}
    assert e["fields"] == 2 * 49 * 8 * 365 and 500 < e["traffic_GB"] < 600 and e["storage_after_crop_MB"] < 200
    assert e["download_MB_per_run"] == {0: 764.4, 12: 764.4} and e["storage_before_crop_GB"] == e["traffic_GB"]
    with pytest.raises(KeyError):
        H.Config(name="x", bbox=[0, 0, 1, 1], root=".", variables=["huss"]).check()
    with pytest.raises(ValueError):
        H.Config(name="x", bbox=[1, 0, 0, 1], root=".").check()


def test_archive_keeps_the_forecast_as_published(cfg):
    m = Mirror()
    rep = H.update(cfg, "2026-12-09", "2026-12-09", getter=m, now=NOW)
    assert rep["archived"] == ["2026-12-09 00z", "2026-12-09 12z"] and rep["failed"] == {}
    d = H.run_dir(cfg, pd.Timestamp("2026-12-09 12:00"))
    ds = xr.open_dataset(d / "run.nc")
    assert list(ds.step.values / np.timedelta64(1, "h")) == [0, 3, 6, 9, 12] and sorted(ds.data_vars) == ["2t", "ssrd", "tp"]
    assert str(ds.init_time.values)[:16] == "2026-12-09T12:00"
    assert str(ds.valid_time.values[-1])[:16] == "2026-12-10T00:00"
    assert np.allclose(ds.tp.values[:, 0, 0], 0.001 * np.array([0, 3, 6, 9, 12]))     # still accumulated
    assert ds.tp.attrs["units"] == "m" and ds.ssrd.attrs["units"] == "J m**-2"
    man = json.loads((d / "manifest.json").read_text())
    assert man["records"][1]["messages"][0]["step"] == "3" and len(man["records"][1]["messages"][0]["md5"]) == 32
    assert not (d / "partial").exists()
    assert H.verify(cfg) == []
    n = len(m.calls)
    again = H.update(cfg, "2026-12-09", "2026-12-09", getter=m, now=NOW)        # nothing twice
    assert again["todo"] == [] and len(m.calls) == n


def test_missing_runs_resume_and_integrity(cfg):
    run = pd.Timestamp("2026-12-09 12:00")
    rep = H.update(cfg, "2026-12-09", "2026-12-09", getter=Mirror(absent=[pd.Timestamp("2026-12-09 00:00")],
                                                                  broken=[(run, 9)]), now=NOW)
    assert rep["archived"] == [] and set(rep["failed"]) == {"2026-12-09 00z", "2026-12-09 12z"}
    st = H.status(cfg, "2026-12-09", "2026-12-09", now=NOW)
    assert st["missing"] == ["2026-12-09 00z"] and st["partial"] == ["2026-12-09 12z"]
    parts = sorted(p.name for p in (H.run_dir(cfg, run) / "partial").iterdir())
    assert "step_009.nc" not in parts and "step_000.nc" in parts
    m = Mirror()
    rep = H.update(cfg, "2026-12-09", "2026-12-09", getter=m, now=NOW)
    assert rep["archived"] == ["2026-12-09 00z", "2026-12-09 12z"]
    fetched_12z = {c for c in m.calls if c.startswith("20261209/12z")}
    assert all("-9h-" in c for c in fetched_12z)                     # only the step that had failed
    f = H.run_dir(cfg, run) / "run.nc"
    f.write_bytes(f.read_bytes()[:-10] + b"0123456789")
    assert any("does not match" in p for p in H.verify(cfg))


def test_lock_dry_run_and_cli(cfg, tmp_path):
    rep = H.update(cfg, "2026-12-09", "2026-12-09", dry_run=True, now=NOW)
    assert rep["todo"] == ["2026-12-09 00z", "2026-12-09 12z"] and not (tmp_path / "arch").exists()
    lock = tmp_path / "arch" / "yeso" / ".lock"
    lock.parent.mkdir(parents=True)
    lock.write_text("1")
    with pytest.raises(H.Locked):
        H.update(cfg, "2026-12-09", "2026-12-09", getter=Mirror(), now=NOW)
    lock.unlink()
    yml = tmp_path / "c.yaml"
    yml.write_text(f"name: yeso\nbbox: [-70.3, -33.8, -69.8, -33.4]\nroot: {(tmp_path / 'arch').as_posix()}\n"
                   "max_step: 12\nvariables: [tas, pr]\n")
    assert H.main(["estimate", str(yml), "--days", "30"]) == 0
    assert H.main(["update", str(yml), "--start", "2026-12-09", "--dry-run"]) == 0
