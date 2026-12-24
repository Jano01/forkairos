import json
from pathlib import Path
import zipfile

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import box

from forkairos import Domain
from forkairos.adapters import era5
from forkairos.app import core, runner

from test_adapter_era5 import FakeCDS


@pytest.fixture
def basin():
    return gpd.GeoDataFrame(geometry=[box(-70.1, -33.7, -69.8, -33.4)], crs="EPSG:4326")


def test_read_basin_formats(basin, tmp_path):
    utm = basin.to_crs("EPSG:32719")
    utm.to_file(tmp_path / "b.gpkg")
    utm.to_file(tmp_path / "b.geojson", driver="GeoJSON")
    (tmp_path / "shp").mkdir()
    utm.to_file(tmp_path / "shp" / "b.shp")
    with zipfile.ZipFile(tmp_path / "b.zip", "w") as z:
        for f in (tmp_path / "shp").iterdir():
            z.write(f, f"cuenca/{f.name}")
    for name in ("b.gpkg", "b.geojson", "b.zip"):
        g = core.read_basin(tmp_path / name)
        assert g.crs.to_epsg() == 32719
        assert core.basin_area_km2(g) == pytest.approx(core.basin_area_km2(basin), rel=1e-3)


def test_read_basin_rejects_zip_without_vector(tmp_path):
    with zipfile.ZipFile(tmp_path / "x.zip", "w") as z:
        z.writestr("readme.txt", "nothing")
    with pytest.raises(ValueError, match="no vector file"):
        core.read_basin(tmp_path / "x.zip")


def test_planned_cells_match_the_era5_download(basin, tmp_path):
    """The cells drawn before downloading are the ones the CDS returns."""
    domain = Domain(gdf=basin, buffer_km=0)
    cells = core.planned_cells(core.providers()["era5_cds"], domain)
    f = era5.fetch(domain, "2020-07-01", "2020-07-01", ["tas"], cache_dir=tmp_path, client=FakeCDS())
    got = {(round(a, 4), round(b, 4)) for a in f.ds.lat.values for b in f.ds.lon.values}
    assert {(round(a, 4), round(b, 4)) for a, b in zip(cells.lat, cells.lon)} == got
    assert cells.union_all().contains(domain.geometry)


def test_planned_cells_open_meteo(basin):
    domain = Domain(gdf=basin, buffer_km=0)
    cells = core.planned_cells(core.providers()["openmeteo:era5_land"], domain)
    assert len(cells) == 5 * 5 and cells.union_all().buffer(1e-9).contains(domain.geometry)


def _toy(hours=48):
    t = pd.date_range("2020-07-01 01:00", periods=hours, freq="h")
    lat, lon = np.array([-33.5, -33.25]), np.array([-70.0, -69.75])
    shape = (t.size, lat.size, lon.size)
    ds = xr.Dataset({"tas": (("time", "lat", "lon"), np.full(shape, 273.15 + 5.0)),
                     "pr": (("time", "lat", "lon"), np.full(shape, 1.0 / 3600.0)),     # 1 mm/h
                     "orog": (("lat", "lon"), np.array([[3000.0, 3500.0], [2500.0, 4000.0]]))},
                    coords={"time": t, "lat": lat, "lon": lon})
    ds["pr"].attrs["cell_methods"] = "time: mean"
    ds["pr"][:, 0, 0] = 2.0 / 3600.0
    return ds


def test_basin_weights_follow_the_basin_area():
    ds = _toy()
    inside = gpd.GeoDataFrame(geometry=[box(-70.1, -33.6, -69.9, -33.4)], crs="EPSG:4326")  # cell (-33.5,-70)
    w = core.basin_weights(ds, inside)
    assert float(w.sum()) == pytest.approx(1.0)
    assert float(w.sel(lat=-33.5, lon=-70.0)) == pytest.approx(1.0)
    half = gpd.GeoDataFrame(geometry=[box(-70.1, -33.6, -69.65, -33.4)], crs="EPSG:4326")
    w = core.basin_weights(ds, half)
    assert float(w.sel(lat=-33.5, lon=-70.0)) == pytest.approx(0.5, abs=0.01)
    far = gpd.GeoDataFrame(geometry=[box(10, 10, 11, 11)], crs="EPSG:4326")
    assert core.basin_weights(ds, far) is None


def test_series_units_and_daily_precipitation():
    ds = _toy()
    t = core.series(ds, "tas", "D", how="mean")
    assert t.iloc[0] == pytest.approx(5.0)                        # degC
    # 48 hourly values from 01:00 on day 1 to 00:00 on day 3: each 1 mm/h value belongs
    # to the hour before its stamp, so exactly 24 mm on day 1 and 24 mm on day 2.
    p = core.series(ds, "pr", "D", how="mean")
    assert list(p.index.strftime("%m-%d")) == ["07-01", "07-02"]
    assert p.tolist() == pytest.approx([24 * 1.25, 24 * 1.25])    # one cell rains 2 mm/h
    one = core.series(ds, "pr", "D", how="cell", cell=(-33.5, -70.0))
    assert one.tolist() == pytest.approx([48.0, 48.0])


def test_summary_and_monthly_table():
    ds = _toy()
    s = core.summary(ds)
    assert s.loc["pr", "total"] == pytest.approx(48 * 1.25)
    assert s.loc["tas", "media"] == pytest.approx(5.0)
    assert s.loc["pr", "máximo"] == pytest.approx(24 * 1.25)      # daily, not hourly
    m = core.monthly_table(ds)
    assert m.index.tolist() == ["2020-07"]


def test_summary_direction_is_circular():
    ds = _toy()
    ds["sfcWindDir"] = ds["tas"] * 0 + xr.DataArray(np.r_[[350.0, 10.0] * 24], dims="time")
    assert core.summary(ds).loc["sfcWindDir", "media"] == pytest.approx(0.0, abs=1e-6) or \
        core.summary(ds).loc["sfcWindDir", "media"] == pytest.approx(360.0, abs=1e-6)


def test_result_cells_carry_altitude_and_means():
    cells = core.result_cells(_toy())
    assert len(cells) == 4 and cells.orog.max() == 4000.0
    assert cells.tas.iloc[0] == pytest.approx(273.15 + 5.0)


def test_job_runs_in_a_folder(basin, tmp_path, monkeypatch):
    real = era5.fetch
    monkeypatch.setattr(era5, "fetch", lambda *a, **k: real(*a, client=FakeCDS(), **k))
    prov = core.providers()["era5_cds"]
    job = core.new_job(tmp_path, prov, basin, "Río Yeso", 0.0, "2020-07-01", "2020-07-02",
                       ["tas", "pr"], cache_root=tmp_path)
    assert core.read_job(job)["state"] == "queued"
    assert runner.main([str(job)]) == 0
    j = core.list_jobs(tmp_path)[0]
    assert j["state"] == "done" and j["result"].exists() and j["name"] == "Río Yeso"
    ds, provenance = core.open_result(j["result"])
    assert ds.sizes["time"] == 48 and provenance["product"].startswith("ERA5")


def test_arco_job_and_estimate(basin, tmp_path, monkeypatch):
    pytest.importorskip("numcodecs")
    from forkairos.adapters import era5_arco
    from test_adapter_era5_arco import FakeStore
    monkeypatch.setattr(era5_arco, "http_getter", lambda *a, **k: FakeStore())
    prov = core.providers()["era5_arco"]
    domain = Domain(gdf=basin, buffer_km=0)
    assert len(core.planned_cells(prov, domain)) == 9
    est = core.estimate(prov, domain, "2020-07-01", "2020-07-31")
    assert est["traffic_gb"] == pytest.approx(31 * 24 * 8 * 2.5 / 1024 + 0.0, abs=0.1)
    job = core.new_job(tmp_path, prov, basin, "Yeso", 0.0, "2020-07-01", "2020-07-01",
                       ["tas", "pr"], cache_root=tmp_path)
    assert runner.main([str(job)]) == 0
    j = core.read_job(job)
    assert j["state"] == "done" and (tmp_path / ".cache_era5_arco").is_dir()
    ds, provenance = core.open_result(j["result"])
    assert ds.sizes["time"] == 24 and ds.sizes["lat"] * ds.sizes["lon"] == 9
    assert provenance["config"]["adapter"] == "era5_arco"


def test_failed_job_is_recorded(basin, tmp_path):
    prov = core.providers()["era5_cds"]
    job = core.new_job(tmp_path, prov, basin, "x", 0.0, "2020-07-01", "2020-07-01", ["nope"],
                       cache_root=tmp_path)
    assert runner.main([str(job)]) == 1
    j = core.read_job(job)
    assert j["state"] == "failed" and "KeyError" in j["error"]


def test_running_job_without_process_is_lost(basin, tmp_path):
    prov = core.providers()["era5_cds"]
    job = core.new_job(tmp_path, prov, basin, "x", 0.0, "2020-07-01", "2020-07-01", ["tas"],
                       cache_root=tmp_path)
    core.write_state(job, "running", pid=2 ** 22 + 12345)
    assert core.read_job(job)["state"] == "lost"


def test_estimate_counts_cds_requests(basin):
    domain = Domain(gdf=basin, buffer_km=0)
    est = core.estimate(core.providers()["era5_cds"], domain, "2020-07-15", "2020-09-02", [700])
    assert est["requests"] == 3 * 2 + 1 and est["cells"] == 9


def test_ui_renders(basin, tmp_path):
    """Smoke test of the Streamlit page, without a browser."""
    st_testing = pytest.importorskip("streamlit.testing.v1")
    from pathlib import Path
    script = Path(core.__file__).with_name("ui.py")
    at = st_testing.AppTest.from_file(str(script), default_timeout=60)
    at.run()
    assert not at.exception
    at.sidebar.text_input[0].set_value(str(tmp_path)).run()
    at.sidebar.radio[0].set_value("Caja (bbox)").run()
    assert not at.exception
    ds = _toy()
    path = tmp_path / "toy.nc"
    ds.to_netcdf(path)
    at.session_state["result"] = (str(path), *core.open_result(path))
    at.run()
    assert not at.exception, at.exception


@pytest.mark.parametrize("lapse", ["constant", "levels", "none"])
def test_export_chm_from_an_app_result(basin, tmp_path, monkeypatch, lapse):
    pytest.importorskip("numcodecs")
    from forkairos.adapters import era5_arco
    from test_adapter_era5_arco import FakeStore
    monkeypatch.setattr(era5_arco, "http_getter", lambda *a, **k: FakeStore())
    monkeypatch.setattr(era5_arco, "LEVELS", (500, 600, 700, 850))
    prov = core.providers()["era5_arco"]
    job = core.new_job(tmp_path, prov, basin, "Yeso", 0.0, "2020-07-01", "2020-07-01", [],
                       pressure_levels=[700, 600, 500], cache_root=tmp_path)
    assert runner.main([str(job)]) == 0
    result = core.read_job(job)["result"]
    ds, _ = core.open_result(result)
    assert core.lapse_options(ds) == ["constant", "levels", "none"]
    out, notes = core.export_chm(result, lapse, 0.006)
    chm_ds = xr.open_dataset(out)
    assert {"t", "rh", "p", "u", "vw_dir", "Qsi", "Qli", "press", "z"} <= set(chm_ds.data_vars)
    assert "plev" not in chm_ds.dims and chm_ds["t"].attrs["units"] == "C"
    if lapse == "none":
        assert "t_lapse_rate" not in chm_ds
    else:
        assert chm_ds["t_lapse_rate"].dims == ("time", "latitude", "longitude")
        if lapse == "constant":
            assert float(chm_ds["t_lapse_rate"].mean()) == pytest.approx(0.006)
        else:
            assert any("two lowest pressure levels" in n for n in notes)
    record = json.loads(Path(str(out) + ".json").read_text(encoding="utf-8"))
    assert record["config"]["adapter"] == "era5_arco" and record["config"]["writer"]["format"] == "chm-1.5-cf"
    assert any(i.get("path", "").endswith("result.nc") for i in record["inputs"])


def test_export_chm_refuses_incomplete_results(basin, tmp_path, monkeypatch):
    real = era5.fetch
    monkeypatch.setattr(era5, "fetch", lambda *a, **k: real(*a, client=FakeCDS(), **k))
    job = core.new_job(tmp_path, core.providers()["era5_cds"], basin, "x", 0.0, "2020-07-01", "2020-07-01",
                       ["tas", "pr"], cache_root=tmp_path)
    assert runner.main([str(job)]) == 0
    with pytest.raises(ValueError, match="faltan variables"):
        core.export_chm(core.read_job(job)["result"])


def test_chm_coverage(basin):
    import xarray as xr
    ds = xr.Dataset(coords={"lat": [-33.75, -33.5, -33.25], "lon": [-70.25, -70.0, -69.75]})
    assert core.chm_coverage(ds, basin) == pytest.approx(1.0)
    small = xr.Dataset(coords={"lat": [-33.75, -33.5], "lon": [-70.0, -69.75]})
    assert 0.0 < core.chm_coverage(small, basin) < 1.0


def test_dem_only_job(basin, tmp_path, monkeypatch):
    from forkairos import dem
    from test_dem import FakeTiles
    monkeypatch.setattr(dem, "http_opener", lambda *a, **k: FakeTiles())
    assert "none" in core.dem_options() and "cop30" in core.dem_options()
    assert any("EGM96" in n for n in core.dem_notes("nasadem")) and core.dem_notes("none") == []
    prov = core.providers()["era5_cds"]
    with pytest.raises(ValueError, match="dem_only needs"):
        core.new_job(tmp_path, prov, basin, "x", 0.0, "2020-07-01", "2020-07-01", [], dem_only=True)
    job = core.new_job(tmp_path, prov, basin, "Yeso", 1.0, "2020-07-01", "2020-07-01", [],
                       cache_root=tmp_path, dem_product="cop90", dem_resolution=500.0, dem_only=True)
    assert runner.main([str(job)]) == 0
    j = core.read_job(job)
    assert j["state"] == "done" and j["result"] is None and j["dem_file"].name == "dem_cop90.tif"
    assert j["dem"] == {"product": "cop90", "resolution": 500.0, "only": True}   # not overwritten by the state
    assert "dem-cop90" in job.name and core.list_jobs(tmp_path)[0]["dem"]["only"]
    info = core.dem_summary(j["dem_file"])
    assert info["resolution_m"] == 500 and info["crs"] == "EPSG:32719" and info["empty"] == 0
    assert 2000 < info["mean"] < 4000 and "Copernicus" in info["product"]


def test_forcing_job_with_dem_and_failed_dem(basin, tmp_path, monkeypatch):
    from forkairos import dem
    from test_dem import FakeTiles
    real = era5.fetch
    monkeypatch.setattr(era5, "fetch", lambda *a, **k: real(*a, client=FakeCDS(), **k))
    monkeypatch.setattr(dem, "http_opener", lambda *a, **k: FakeTiles())
    prov = core.providers()["era5_cds"]
    job = core.new_job(tmp_path, prov, basin, "Yeso", 0.0, "2020-07-01", "2020-07-01", ["tas"],
                       cache_root=tmp_path, dem_product="cop90", dem_resolution=1000.0)
    assert runner.main([str(job)]) == 0
    j = core.read_job(job)
    assert j["result"].exists() and j["dem_file"].exists() and not j.get("dem_error")

    def broken(*a, **k):
        def open_tile(*a):
            raise OSError("no network")
        return open_tile
    monkeypatch.setattr(dem, "http_opener", broken)
    job = core.new_job(tmp_path, prov, basin, "Yeso", 0.0, "2020-07-01", "2020-07-01", ["tas"],
                       cache_root=tmp_path, dem_product="cop90")
    assert runner.main([str(job)]) == 0                  # the forcing does not depend on the DEM
    j = core.read_job(job)
    assert j["state"] == "done" and j["result"].exists() and "no network" in j["dem_error"]
    assert j["dem_file"] is None


def test_ui_dem_selector(tmp_path):
    st_testing = pytest.importorskip("streamlit.testing.v1")
    at = st_testing.AppTest.from_file(str(Path(core.__file__).with_name("ui.py")), default_timeout=60)
    at.run()
    at.sidebar.text_input[0].set_value(str(tmp_path)).run()
    at.sidebar.radio[0].set_value("Caja (bbox)").run()
    sel = next(s for s in at.sidebar.selectbox if s.label == "Modelo de elevación")
    sel.set_value("nasadem").run()
    assert not at.exception, at.exception
    assert any("EGM96" in c.value for c in at.sidebar.caption)
    next(c for c in at.sidebar.checkbox if c.label.startswith("Solo el DEM")).check().run()
    assert not at.exception, at.exception
    assert any("Solo DEM" in m.value for m in at.markdown)


def test_window_launcher(tmp_path, monkeypatch):
    from forkairos.app import window
    fake = tmp_path / "chrome.exe"
    fake.write_text("")
    assert window.find_browser(str(fake)) == str(fake)
    opened, started = [], []
    monkeypatch.setattr(window, "open_window", lambda url, b: opened.append((url, b)))
    monkeypatch.setattr(window, "start_server", lambda *a: started.append(a))
    monkeypatch.setattr(window, "is_up", lambda port: True)            # already running: reuse it
    assert window.main(["--port", "8600", "--browser", str(fake)]) == 0
    assert opened == [("http://localhost:8600", str(fake))] and started == []
