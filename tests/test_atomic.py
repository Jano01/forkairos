"""Interrupted writes never leave a truncated file under the final name (directive §10)."""
import json
from pathlib import Path

import pytest

from forkairos import Domain, io
from forkairos.adapters import local
from forkairos.adapters import open_meteo as om
from forkairos.provenance import Provenance
from forkairos.writers import chm
from test_adapter_local import chm14_file
from test_adapter_open_meteo import FakeSession
from test_cf import _with_period
from test_scaling import source


def test_atomic_target_keeps_previous_file_on_error(tmp_path):
    out = tmp_path / "a.nc"
    out.write_text("previous")
    with pytest.raises(RuntimeError):
        with io.atomic_target(out) as tmp:
            tmp.write_text("half")
            raise RuntimeError("interrupted")
    assert out.read_text() == "previous"
    assert not (tmp_path / "a.nc.part").exists()


def test_write_intermediate_interrupted(tmp_path, monkeypatch):
    def boom(ds, path):
        path.write_text("truncated")
        raise KeyboardInterrupt
    monkeypatch.setattr(io, "_write_encoded", boom)
    out = tmp_path / "r.nc"
    with pytest.raises(KeyboardInterrupt):
        io.write_intermediate(_with_period(source(times=24)), out, Provenance(product="t"))
    assert not out.exists() and not (tmp_path / "r.nc.part").exists()


def test_chm_writer_interrupted_leaves_nothing(tmp_path, monkeypatch):
    import xarray as xr

    def boom(self, path, *a, **k):
        Path(path).write_text("truncated")
        raise OSError("disk full")
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    monkeypatch.setattr(xr.Dataset, "to_netcdf", boom)
    out = tmp_path / "out" / "chm.nc"
    with pytest.raises(OSError):
        chm.write(f.ds, out, f.provenance)
    assert list(out.parent.iterdir()) == []


def test_open_meteo_truncated_cache_entry_is_downloaded_again(tmp_path):
    dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
    s = FakeSession()
    om.fetch(dom, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=s)
    first = s.calls
    entries = list(tmp_path.glob("openmeteo_*.json"))
    assert entries and not list(tmp_path.glob("*.part"))
    for e in entries:                                   # as an interrupted write would leave them
        e.write_text(e.read_text()[:50])
    f = om.fetch(dom, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=s)
    assert s.calls == 2 * first and f.ds.sizes["time"] == 24
    for e in tmp_path.glob("openmeteo_*.json"):
        json.loads(e.read_text())
