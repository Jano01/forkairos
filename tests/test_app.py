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
    assert j["dem"] == {"product": "cop90", "resolution": 500.0, "only": True, "missing_tiles": "error"}   # not overwritten by the state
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


def test_progress_from_log():
    log = ("2026-12-24 10:50:45,333 INFO DEM nasadem: x.tif\n"
           "2026-12-24 10:51:10,856 INFO ARCO-ERA5 1/200 arco_2020-07-01_a.nc (20 s)\n"
           "2026-12-24 10:52:50,000 INFO ARCO-ERA5 5/200 arcoplev_x_2020-07-03_a.nc (120 s)\n")
    import time
    at = time.mktime(time.strptime("2026-12-24 10:52:50", "%Y-%m-%d %H:%M:%S"))
    p = core.progress(log, now=at + 60)
    assert (p["source"], p["done"], p["total"]) == ("ARCO-ERA5", 5, 200)
    assert p["pace_s"] == 24 and p["left_s"] == pytest.approx(24 * 195 - 60)
    assert core.progress("nothing here") is None
    p = core.progress("2026-12-24 10:00:00,1 INFO CDS 2/7 era5_2020-07.nc (7200 s)\n", now=at)
    assert p["source"] == "CDS" and p["fraction"] == pytest.approx(2 / 7)
    assert [core.duration_text(x) for x in (30, 600, 3 * 3600 + 1200, 50 * 3600)] == \
        ["~30 s", "~10 min", "~3 h 20 min", "~2 días 2 h"]


def test_cds_logs_progress(basin, tmp_path, caplog):
    import logging
    domain = Domain(gdf=basin, buffer_km=0)
    with caplog.at_level(logging.INFO, logger="forkairos.adapters.era5"):
        era5.fetch(domain, "2020-07-01", "2020-08-31", ["tas"], cache_dir=tmp_path, client=FakeCDS())
    p = core.progress("\n".join(f"2026-12-24 10:00:00,0 INFO {r.getMessage()}" for r in caplog.records))
    assert p is not None and p["source"] == "CDS" and p["done"] == p["total"]


def test_cancel_and_resume(basin, tmp_path, monkeypatch):
    import os, subprocess, sys
    psutil = pytest.importorskip("psutil")
    prov = core.providers()["era5_cds"]
    job = core.new_job(tmp_path, prov, basin, "x", 0.0, "2020-07-01", "2020-07-01", ["tas"], cache_root=tmp_path)
    # a stand-in for the runner: same command-line markers, just sleeps
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)", "forkairos.app.runner", str(job)])
    core.write_state(job, "running", pid=p.pid)
    assert core.cancel(job) is True
    p.wait(timeout=15)                                   # raises if it is still running
    j = core.read_job(job)
    assert j["state"] == "cancelled" and "cancelled" in (job / core.LOG_FILE).read_text(encoding="utf-8")
    assert core.cancel(job) is False                     # not running any more
    launched = []
    monkeypatch.setattr(core, "launch", lambda d: launched.append(d) or 4242)
    assert core.resume(job) == 4242 and launched == [job]
    with pytest.raises(ValueError, match="can be resumed"):
        core.write_state(job, "done")
        core.resume(job)


def test_cancel_never_kills_another_program(basin, tmp_path):
    import os
    pytest.importorskip("psutil")
    prov = core.providers()["era5_cds"]
    job = core.new_job(tmp_path, prov, basin, "x", 0.0, "2020-07-01", "2020-07-01", ["tas"], cache_root=tmp_path)
    core.write_state(job, "running", pid=os.getpid())   # a reused pid: this test process
    assert core.cancel(job, timeout=1) is True           # marked cancelled, and pytest is still alive
    assert core.read_job(job)["state"] == "cancelled"


def test_availability_from_metadata_and_fallback(tmp_path):
    import datetime as dt
    P = core.providers()
    arco = {"metadata": {".zattrs": {"valid_time_start": "1940-01-01", "valid_time_stop": "2026-09-30",
                                     "valid_time_stop_era5t": "2026-12-18"}}}
    a = core.availability(P["era5_arco"], fetch_json=lambda url: arco)
    # last whole day: its last interval ends at 2026-12-18 00:00, the last stamp in the store
    assert (a["start"], a["end"], a["live"]) == (dt.date(1940, 1, 1), dt.date(2026, 12, 17), True)
    assert "2026-09-30" in a["note"]
    om = {"data_end_time": pd.Timestamp("2026-12-19").timestamp(),
          "last_run_initialisation_time": pd.Timestamp("2026-12-24 06:00").timestamp()}
    a = core.availability(P["openmeteo:era5_land"], fetch_json=lambda url: om)
    assert (a["start"], a["end"]) == (dt.date(1950, 1, 1), dt.date(2026, 12, 18))
    a = core.availability(P["openmeteo:gfs025"], fetch_json=lambda url: om, today=pd.Timestamp("2026-12-24"))
    assert a["start"] == dt.date(2026, 9, 22)
    def offline(url):
        raise OSError("no network")
    a = core.availability(P["era5_cds"], fetch_json=offline, today=pd.Timestamp("2026-12-24"))
    assert a["live"] is False and a["end"] == dt.date(2026, 12, 18) and "no pude" in a["note"]
    path = tmp_path / "f.nc"
    xr.Dataset(coords={"time": pd.date_range("2017-04-01", "2021-03-31", freq="D")}).to_netcdf(path)
    spec = next(k for k in P if k.startswith("local:"))
    a = core.availability(P[spec], str(path))
    # the last stamp, 2021-03-31 00:00, closes the day 2021-03-30
    assert (a["start"], a["end"]) == (dt.date(2017, 4, 1), dt.date(2021, 3, 30))


def test_progress_ignores_a_pause():
    lines, t = [], 0
    for k in range(1, 25):
        t += 130 if k % 2 == 0 else 20            # niveles / superficie
        if k == 21:
            t += 48 * 3600                        # el PC suspendido dos días
        lines.append(f"2026-12-24 12:00:00,0 INFO ARCO-ERA5 {k}/367 f.nc ({t} s)")
    p = core.progress("\n".join(lines), now=time_of("2026-12-24 12:00:00"))
    assert 20 <= p["pace_s"] <= 130               # not the ~7,000 s/part of the mean


def time_of(stamp):
    import time
    return time.mktime(time.strptime(stamp, "%Y-%m-%d %H:%M:%S"))


def test_ui_hres_provider(tmp_path, monkeypatch):
    st_testing = pytest.importorskip("streamlit.testing.v1")
    monkeypatch.setattr(core, "_exists", lambda url, timeout=10.0: False)    # offline: rule-based dates
    at = st_testing.AppTest.from_file(str(Path(core.__file__).with_name("ui.py")), default_timeout=60)
    at.run()
    at.sidebar.text_input[0].set_value(str(tmp_path)).run()
    at.sidebar.radio[0].set_value("Caja (bbox)").run()
    next(s for s in at.sidebar.selectbox if s.label == "Producto").set_value("ecmwf_open:0p1").run()
    assert not at.exception, at.exception
    levels = next(m for m in at.sidebar.multiselect if m.label.startswith("Niveles"))
    assert 750 not in levels.options and "700" in [str(o) for o in levels.options]
    assert any("Datos disponibles" in c.value and "2026-10-21" in c.value for c in at.sidebar.caption)


def test_export_musa_from_an_app_result(basin, tmp_path, monkeypatch):
    from forkairos import dem
    from test_dem import FakeTiles
    real = era5.fetch
    monkeypatch.setattr(era5, "fetch", lambda *a, **k: real(*a, client=FakeCDS(), **k))
    monkeypatch.setattr(dem, "http_opener", lambda *a, **k: FakeTiles())
    prov = core.providers()["era5_cds"]
    job = core.new_job(tmp_path, prov, basin, "Yeso", 2.0, "2020-07-01", "2020-07-02",
                       ["tas", "tdps", "pr", "rsds", "rlds", "uas", "vas", "ps"], cache_root=tmp_path,
                       dem_product="cop90", dem_resolution=500.0)
    assert runner.main([str(job)]) == 0
    j = core.read_job(job)
    ds, _ = core.open_result(j["result"])
    assert core.musa_lapse_options(ds) == ["auto", "constant"]        # no pressure levels

    grid = core.musa_grid(j["result"], j["dem_file"], 2000.0)
    assert grid["crs"] == "EPSG:32719" and grid["cells"] == grid["nx"] * grid["ny"] > 0
    assert all(v % 2000 == 0 for v in grid["bounds"])

    out = core.export_musa(j["result"], resolution_m=2000.0, freq="D")
    files = sorted(out["forcing_dir"].glob("*.nc"))
    # written chunk by chunk through the scaled file: the same forcing as scaling in memory
    from forkairos.provenance import Provenance
    from forkairos.scaling import ScalingOptions, Target, downscale
    from forkairos.writers import musa
    tg = Target.from_dem(str(j["dem_file"]), grid["bounds"], 2000.0, horizon_buffer_m=grid["horizon_buffer_m"])
    whole, _ = downscale(ds, tg, ScalingOptions(model="fsm2", fixed_lapse_rate=0.0065))
    ref = musa.write(whole, tmp_path / "ref", Provenance(product="ref"), freq="D")
    assert (out["forcing_dir"].parent / "scaled" / "scaled.nc").exists()
    for a_, b_ in zip(files, ref):
        with xr.open_dataset(a_) as fa, xr.open_dataset(b_) as fb:
            assert set(fa.data_vars) == set(fb.data_vars)
            for v in fa.data_vars:
                np.testing.assert_allclose(fa[v].values, fb[v].values, rtol=1e-6)
            np.testing.assert_array_equal(fa["time"].values, fb["time"].values)
    assert [f.name for f in files] == ["forcing_2020-07-01.nc", "forcing_2020-07-02.nc"]
    with xr.open_dataset(files[0]) as f0:
        assert {"SW", "LW", "PRECC", "TEMP", "RH", "UA", "PRESS"} <= set(f0.data_vars)
        assert f0["TEMP"].dims == ("time", "northing", "easting")
        assert (f0.sizes["northing"], f0.sizes["easting"]) == (grid["ny"], grid["nx"])
        assert float(f0["TEMP"].std()) > 0                    # scaled with altitude, not copied
    with xr.open_dataset(out["dem"]) as demf:
        assert demf["DEM"].shape == (grid["ny"], grid["nx"])
    assert out["dem"].parent != out["forcing_dir"] and out["mask"].parent != out["forcing_dir"]
    with xr.open_dataset(out["mask"]) as mk:
        m = mk["mask"].values
        assert m.shape == (grid["ny"], grid["nx"]) and set(np.unique(m[~np.isnan(m)])) == {1.0}
        assert 0 < out["active_cells"] == int((m == 1).sum()) <= m.size
    assert out["dt"] == 3600 and out["date_ini"] == pd.Timestamp(ds["time"].values[0]).strftime("%Y-%m-%d %H:%M")
    assert ("tas", "lapse_rate") in out["decisions"]
    record = json.loads(out["provenance"].read_text(encoding="utf-8"))
    assert record["config"]["writer"]["format"] == "musa"
    assert any(str(i.get("path", "")).endswith(".tif") for i in record["inputs"])
    # again: the forcing folder is replaced, not mixed
    out = core.export_musa(j["result"], resolution_m=2000.0, lapse="constant", lapse_value=0.006, freq="MS")
    assert [f.name for f in sorted(out["forcing_dir"].glob("*.nc"))] == ["forcing_2020-07-01.nc"]
    assert any(d.get("parameters", {}).get("lapse_rate") == 0.006
               for d in json.loads(out["provenance"].read_text(encoding="utf-8"))["scaling"])


def test_export_musa_needs_a_dem(basin, tmp_path, monkeypatch):
    real = era5.fetch
    monkeypatch.setattr(era5, "fetch", lambda *a, **k: real(*a, client=FakeCDS(), **k))
    job = core.new_job(tmp_path, core.providers()["era5_cds"], basin, "x", 0.0, "2020-07-01", "2020-07-01",
                       ["tas", "pr"], cache_root=tmp_path)
    assert runner.main([str(job)]) == 0
    with pytest.raises(ValueError, match="no tiene DEM"):
        core.export_musa(core.read_job(job)["result"])


def test_ui_musa_export(basin, tmp_path, monkeypatch):
    st_testing = pytest.importorskip("streamlit.testing.v1")
    from forkairos import dem
    from test_dem import FakeTiles
    real = era5.fetch
    monkeypatch.setattr(era5, "fetch", lambda *a, **k: real(*a, client=FakeCDS(), **k))
    monkeypatch.setattr(dem, "http_opener", lambda *a, **k: FakeTiles())
    job = core.new_job(tmp_path, core.providers()["era5_cds"], basin, "Yeso", 2.0, "2020-07-01", "2020-07-01",
                       ["tas", "tdps", "pr", "rsds", "rlds", "uas", "vas", "ps"], cache_root=tmp_path,
                       dem_product="cop90", dem_resolution=500.0)
    assert runner.main([str(job)]) == 0
    result = core.read_job(job)["result"]
    at = st_testing.AppTest.from_file(str(Path(core.__file__).with_name("ui.py")), default_timeout=120)
    at.run()
    at.sidebar.text_input[0].set_value(str(tmp_path)).run()
    at.session_state["result"] = (str(result), *core.open_result(result))
    at.run()
    assert not at.exception, at.exception
    assert any(s.value == "Exportar a MuSA (FSM2)" for s in at.subheader)
    next(n for n in at.number_input if n.label.startswith("Resolución de la grilla MuSA")).set_value(2000.0).run()
    assert any("celdas de 2000 m" in c.value for c in at.caption)
    next(b for b in at.button if b.label == "Escribir forzante MuSA").click().run()
    assert not at.exception, at.exception
    assert not at.error, [e.value for e in at.error]
    assert any("dt = 3600" in c.value and "nc_maks_path" in c.value for c in at.code)
    assert len(list((job / "musa" / "forcing").glob("*.nc"))) == 1
