"""The app with the v0.3 sources: WRF-SAAG (projected, regridded for CHM) and CR2MET
(a daily reference kept as it is). Offline: the adapters read the synthetic archives of
test_adapter_wrf_saag and test_adapter_cr2met."""
import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import box

from forkairos import Domain
from forkairos.adapters import cr2met, wrf_saag
from forkairos.app import core, runner

from test_adapter_cr2met import Server
from test_adapter_wrf_saag import DAY, archive, domain  # noqa: F401  (fixture)

YESO = gpd.GeoDataFrame(geometry=[box(-70.1, -33.7, -69.8, -33.4)], crs="EPSG:4326")


def test_providers_cells_availability_and_estimates(monkeypatch):
    P = core.providers()
    assert "wrf_saag" in P and {f"cr2met:{v}" for v in cr2met.VERSIONS} <= set(P)
    assert P["cr2met:v2.5"].variables == cr2met.AVAILABLE["v2.5"] and "sf" not in P["cr2met:v2.5_R1"].variables
    d = Domain(gdf=YESO, buffer_km=0)
    cells = core.planned_cells(P["wrf_saag"], d)
    assert 100 <= len(cells) <= 200     # ~28 x 33 km of 4 km cells, widened by a cell and padded by one
    est = core.estimate(P["wrf_saag"], d, "2020-07-01", "2020-07-01")
    assert 0.3 < est["traffic_gb"] < 1.0                # one day: whole chunks of 25 hourly files
    a = core.availability(P["wrf_saag"])
    assert str(a["start"]) == "2000-01-01" and str(a["end"]) == "2021-12-31"
    monkeypatch.setattr(cr2met, "availability", lambda v, var: ["1960-01", "2021-12"])
    a = core.availability(P["cr2met:v2.5"])
    assert str(a["start"]) == "1960-01-01" and str(a["end"]) == "2021-12-31" and a["live"]
    c = core.planned_cells(P["cr2met:v2.5"], d)
    assert np.allclose((c["lat"].values * 20) % 1, 0.5)
    est = core.estimate(P["cr2met:v2.5_best"], d, "2021-12-01", "2022-01-31")
    assert est["requests"] == 4


def _wrf_job(tmp_path, root, monkeypatch, lat, lon):
    real = wrf_saag.fetch
    monkeypatch.setattr(wrf_saag, "fetch", lambda *a, **k: real(*a, **{**k, "root": root}))
    basin = gpd.GeoDataFrame(geometry=[box(*domain(lat, lon).bbox)], crs="EPSG:4326")
    job = core.new_job(tmp_path, core.providers()["wrf_saag"], basin, "t", 0.0, DAY, DAY,
                       ["tas", "hurs", "pr", "uas", "vas", "rsds", "rlds", "ps"], cache_root=tmp_path)
    assert runner.main([str(job)]) == 0, core.read_job(job).get("error")
    return job, core.read_job(job)["result"]


def test_wrf_saag_job_export_chm_regridded(archive, tmp_path, monkeypatch):  # noqa: F811
    root, lat, lon = archive
    job, result = _wrf_job(tmp_path, root, monkeypatch, lat, lon)
    assert json.loads((job / "job.json").read_text())["max_mb"] == 2000.0
    ds, record = core.open_result(result)
    assert core.is_projected(ds) and record["config"]["adapter"] == "wrf_saag"
    with pytest.raises(ValueError, match="grilla lat-lon"):
        core.export_chm(result)
    out, notes = core.export_chm(result, grid=0.02)
    c = xr.open_dataset(out)
    assert {"t", "rh", "p", "Qsi", "Qli", "u", "vw_dir"} <= set(c.data_vars) and c.sizes["time"] == 24
    assert any("exact overlap" in n for n in notes)
    with pytest.raises(ValueError, match="no está implementado"):
        (tmp_path / "dem.tif").write_bytes(b"")
        core.export_musa(result, tmp_path / "dem.tif", 500.0)
    assert core.series(ds, "pr", "D", "mean").iloc[0] == pytest.approx(3.6 * 24)


def test_cr2met_job_is_a_daily_reference(tmp_path, monkeypatch):
    months = {("v2.5_best", "pr"): ["2021-12", "2022-01"], ("v2.5_best", "txn"): ["2021-12", "2022-01"]}
    orig = {"2021-12": "/x/v2.5_day/a.nc", "2022-01": "/x/v2.5_R1_day/b.nc"}
    srv = Server(tmp_path, months, orig)
    real = cr2met.fetch
    monkeypatch.setattr(cr2met, "fetch", lambda *a, **k: real(*a, **{**k, "session": srv}))
    job = core.new_job(tmp_path, core.providers()["cr2met:v2.5_best"], YESO, "Yeso", 0.0, "2021-12-20",
                       "2022-01-05", ["pr", "txn"], cache_root=tmp_path)
    assert runner.main([str(job)]) == 0, core.read_job(job).get("error")
    result = core.read_job(job)["result"]
    ds, record = core.open_result(result)
    assert core.is_reference(ds) and ds.sizes["time"] == 17
    assert record["config"]["composition_by_month"]["2022-01"]["pr"] == "v2.5_R1"
    s = core.series(ds, "pr", "D", "mean")                     # mm/day as given, no conversion, no shift
    assert s.index[0] == pd.Timestamp("2021-12-20") and float(s.iloc[0]) == pytest.approx(
        float(ds["pr"].isel(time=0).mean()))
    assert core.display_info("pr", ds) == ("Precipitación diaria", "mm/day")
    tab = core.summary(ds)
    assert tab.loc["pr", "total"] == pytest.approx(float(ds["pr"].mean(["lat", "lon"]).sum()))
    assert {"pr [mm/day]", "tmin [Celsius]"} <= set(core.monthly_table(ds).columns)
    with pytest.raises(Exception):
        core.export_chm(result)                                # not the forcing format


def test_ui_with_new_results(archive, tmp_path, monkeypatch):  # noqa: F811
    st_testing = pytest.importorskip("streamlit.testing.v1")
    root, lat, lon = archive
    monkeypatch.setattr(cr2met, "availability", lambda v, var: ["1959-02", "2026-12"])    # offline
    job, result = _wrf_job(tmp_path, root, monkeypatch, lat, lon)
    at = st_testing.AppTest.from_file(str(Path(core.__file__).with_name("ui.py")), default_timeout=120)
    at.run()
    at.sidebar.text_input[0].set_value(str(tmp_path)).run()
    next(s for s in at.sidebar.selectbox if s.label == "Producto").set_value("wrf_saag").run()
    assert not at.exception, at.exception
    at.session_state["result"] = (str(result), *core.open_result(result))
    at.run()
    assert not at.exception, at.exception
    grid = next(r for r in at.radio if r.label == "Grilla del forzante")
    assert "native" not in grid.options
    assert any("No disponible para WRF-SAAG" in i.value for i in at.info)
    next(s for s in at.sidebar.selectbox if s.label == "Producto").set_value("cr2met:v2.5_best").run()
    assert not at.exception, at.exception
