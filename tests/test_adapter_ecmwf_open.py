"""ECMWF Open Data (HRES) adapter: planning, stitching of the runs, de-accumulation, units.

The archive is faked: index files and messages are built here, and ``decode`` is replaced
by one that reads them (a constant per field plus (latitude + 90) / 1000, to check the rows).
The GRIB decoding itself is checked by the network test at the end.
"""
import json

import numpy as np
import pandas as pd
import pytest

from forkairos.adapters import ecmwf_open as E
from forkairos.domain import Domain

DOMAIN = Domain.from_bbox((-70.25, -33.75, -69.85, -33.45), name="yeso")
DAY = "2026-01-15"


def value(param: str, level: str, step: int) -> float:
    """Synthetic field values: accumulations grow linearly with the step."""
    return {"2t": 270.0 + step, "2d": 260.0 + step, "10u": 1.0, "10v": -2.0, "sp": 70000.0,
            "tp": 0.001 * step, "sf": 0.0005 * step, "ssrd": 3600.0 * 100.0 * step,
            "strd": 3600.0 * 250.0 * step, "tcc": 0.5, "z": 9.80665 * 3000.0,
            "t": 250.0 + int(level or 0) / 100, "r": 80.0, "gh": 10000.0 - int(level or 0) * 5}[param]


UNITS = {"2t": "K", "2d": "K", "10u": "m s**-1", "10v": "m s**-1", "sp": "Pa", "tp": "m",
         "sf": "m of water equivalent", "ssrd": "J m**-2", "strd": "J m**-2", "tcc": "(0 - 1)",
         "z": "m**2 s**-2", "t": "K", "r": "%", "gh": "gpm"}


class FakeArchive:
    """Serves ``.index`` and byte ranges of ``.grib2`` files, at the paths of a layout."""

    def __init__(self, layout="ifs", units=None):
        self.layout, self.units, self.calls = layout, {**UNITS, **(units or {})}, []

    def _files(self, path):
        stem = path.rsplit(".", 1)[0]
        name = stem.rsplit("/", 1)[1]
        if self.layout == "ifs" and "/ifs/" not in stem or self.layout == "old" and "/ifs/" in stem:
            return None
        step = int(name.split("-")[1][:-1])
        params = [("z", "")] if step == 0 else [(p, "") for p in ("2t", "2d", "10u", "10v", "sp", "tp", "sf",
                                                                    "ssrd", "strd", "tcc")]
        params += [(p, str(lv)) for p in ("t", "r", "gh") for lv in E.LEVELS] if step else []
        blob, index = b"", []
        for p, lv in params:
            msg = json.dumps({"param": p, "units": self.units[p], "value": value(p, lv, step)}).encode()
            e = {"param": p, "levtype": "pl" if lv else "sfc", "_offset": len(blob), "_length": len(msg)}
            if lv:
                e["levelist"] = lv
            index.append(e)
            blob += msg
        return blob, index

    def __call__(self, path, byte_range=None):
        self.calls.append((path, byte_range))
        files = self._files(path)
        if files is None:
            raise FileNotFoundError(path)
        blob, index = files
        if path.endswith(".index"):
            return "\n".join(json.dumps(e) for e in index).encode()
        a, b = byte_range
        return blob[a:b + 1]


def fake_decode(raw, rows, cols):
    m = json.loads(raw)
    lat = 90 - rows * 0.25
    return {"units": m["units"]}, np.full((len(rows), len(cols)), m["value"]) + (lat[:, None] + 90) / 1000


@pytest.fixture
def fake(monkeypatch):
    monkeypatch.setattr(E, "decode", fake_decode)
    return FakeArchive()


def test_grid_box_and_paths():
    area = E.snapped_area(DOMAIN, 0.25)
    assert area == [-33.25, -70.25, -33.75, -69.75]
    rows, cols, lat, lon = E.box_index(area, 0.25)
    assert lat.tolist() == [-33.25, -33.5, -33.75] and lon.tolist() == [-70.25, -70.0, -69.75]
    assert rows[0] == (90 + 33.25) / 0.25 and cols[0] == (180 - 70.25) / 0.25
    _, cols, _, lon = E.box_index([1.0, 179.5, 0.0, 180.5], 0.5)      # across the date line
    assert cols.tolist() == [719, 0, 1] and lon.tolist() == [179.5, -180.0, -179.5]
    run = pd.Timestamp("2026-12-26 12:00")
    assert E.candidates(run, 6, "0p1", "pl") == ["20261226/12z/ifs/0p1/oper/20261226120000-6h-oper-fc-pl"]
    assert E.candidates(run, 6, "0p25", "sfc")[1] == "20261226/12z/0p25/oper/20261226120000-6h-oper-fc"


def test_plan_refuses_what_the_archive_lacks():
    with pytest.raises(ValueError, match="starts on 2026-10-21"):
        E.plan(DOMAIN, "2026-10-01", "2026-10-30", resolution="0p1")
    with pytest.raises(ValueError, match="starts on 2024-03-06"):
        E.plan(DOMAIN, "2024-02-01", "2024-03-10")
    with pytest.raises(ValueError, match="prsn"):
        E.plan(DOMAIN, "2025-06-01", "2025-06-02", variables=["tas", "prsn"])
    with pytest.raises(ValueError, match="not in ECMWF"):
        E.plan(DOMAIN, DAY, DAY, pressure_levels=[750])
    with pytest.raises(KeyError):
        E.plan(DOMAIN, DAY, DAY, variables=["huss"])
    reqs = E.plan(DOMAIN, "2024-06-01", "2024-06-03", pressure_levels=[700, 500])
    assert len(reqs) == 4 and reqs[-1].dataset == "ecmwf-open-orog"
    assert reqs[-1].body["day"] == "2024-12-03"         # no altitude in the archive before
    assert E.traffic_gb(reqs) > 0


def test_fetch_stitches_runs_and_deaccumulates(fake, tmp_path):
    f = E.fetch(DOMAIN, DAY, "2026-01-16", variables=E.DEFAULT + ["prsn", "clt"], cache_dir=tmp_path,
                pressure_levels=[850, 600], getter=fake)
    ds = f.ds
    t = pd.DatetimeIndex(ds.time.values)
    assert len(t) == 16 and t[0] == pd.Timestamp("2026-01-15 03:00") and t[-1] == pd.Timestamp("2026-01-17")
    assert (np.diff(t) == pd.Timedelta(hours=3)).all()
    cell = ds.sel(lat=-33.25, lon=-70.25)                 # lat -33.25: field + (lat + 90) / 1000
    off = (90 - 33.25) / 1000
    # instantaneous: value at the step of its run (3, 6, 9, 12 for each run)
    assert np.allclose(cell.tas.values[:8], [270 + s + off for s in (3, 6, 9, 12)] * 2)
    # accumulations: 3-hour differences within the run, so constant; the first step of the
    # 12 UTC run starts again from zero (the field is accumulated since the run start)
    assert np.allclose(cell.pr.values[1:4], 1000 * 0.003 / 10800)
    assert np.isclose(cell.pr.values[0], 1000 * (0.003 + off) / 10800)   # step 3 minus nothing
    assert np.allclose(cell.rsds.values[1:4], 100.0) and np.allclose(cell.rlds.values[1:4], 250.0)
    assert np.allclose(cell.clt.values, 0.5 + off)
    assert float(ds.orog.sel(lat=-33.25, lon=-70.25)) == pytest.approx(3000 + off / 9.80665)
    assert ds.plev.values.tolist() == [85000.0, 60000.0]
    assert np.allclose(cell.ta.sel(plev=60000).values, 256 + off)
    assert "hurs" in ds and "sfcWind" in ds
    assert any("not a reanalysis" in n for n in f.provenance.notes)
    # cached: a second fetch reads no file
    n = len(fake.calls)
    E.fetch(DOMAIN, DAY, "2026-01-16", variables=E.DEFAULT + ["prsn", "clt"], cache_dir=tmp_path,
            pressure_levels=[850, 600], getter=fake)
    assert len(fake.calls) == n


def test_old_layout_and_ranges(monkeypatch, tmp_path):
    monkeypatch.setattr(E, "decode", fake_decode)
    old = FakeArchive(layout="old")
    E.fetch(DOMAIN, "2024-12-05", "2024-12-05", cache_dir=tmp_path, getter=old)
    paths = {p for p, _ in old.calls}
    assert any(p.startswith("20241205/00z/0p25/oper/") for p in paths)
    groups = E._ranges([{"_offset": 10, "_length": 5}, {"_offset": 0, "_length": 10}, {"_offset": 20, "_length": 1}])
    assert [[e["_offset"] for e in g] for g in groups] == [[0, 10], [20]]


def test_units_are_checked(monkeypatch, tmp_path):
    monkeypatch.setattr(E, "decode", fake_decode)
    with pytest.raises(ValueError, match="units"):
        E.fetch(DOMAIN, DAY, DAY, cache_dir=tmp_path, getter=FakeArchive(units={"tp": "kg m**-2"}))


def test_app_offers_hres(tmp_path):
    from forkairos.app import core

    prov = core.providers()["ecmwf_open:0p1"]
    assert prov.spacing == 0.1 and 750 not in prov.levels and 700 in prov.levels
    a = core.availability(prov, today=pd.Timestamp("2026-12-27 10:00"),
                          exists=lambda url: "20261226/12z" in url)
    assert a["live"] and str(a["start"]) == "2026-10-21" and str(a["end"]) == "2026-12-26"

    def down(url):
        raise OSError("offline")
    a = core.availability(prov, today=pd.Timestamp("2026-12-27"), exists=down)
    assert not a["live"] and str(a["end"]) == "2026-12-26"
    cells = core.planned_cells(prov, DOMAIN)
    assert len(cells) == 6 * 5
    est = core.estimate(prov, DOMAIN, "2026-11-01", "2026-11-02", [700])
    assert est["traffic_gb"] >= 0 and "error" not in est
    assert "error" in core.estimate(prov, DOMAIN, "2026-01-01", "2026-01-02")
    assert core.progress("2026-12-27 03:00:11,083 INFO ECMWF 1/2 eod_x.nc (23 s)\n")["total"] == 2


@pytest.mark.network
def test_real_day_0p25(tmp_path):
    pytest.importorskip("eccodes")
    f = E.fetch(DOMAIN, "2025-07-01", "2025-07-01", cache_dir=tmp_path, pressure_levels=[700])
    ds = f.ds
    assert ds.sizes["time"] == 8 and ds.sizes["lat"] == 3
    assert 250 < float(ds.tas.mean()) < 290 and float(ds.rsds.max()) > 100
    assert 1500 < float(ds.orog.mean()) < 4500
