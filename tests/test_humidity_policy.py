"""Humidity policy (forkairos.humidity): "error" refuses hurs above saturation, "clip" limits it
to 100 % in the forcing prepared, keeps the other humidity variables consistent, leaves the
input and the intermediate file with the product's values, and records everything.

The app path uses the synthetic WRF-SAAG archive of test_adapter_wrf_saag, with Q2 raised to
be supersaturated in two rows of cells (like WRF-SAAG at altitude in cold hours) and a calm
hour (an undefined wind direction)."""
import json

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import box

from forkairos import Provenance, humidity, io, schema
from forkairos.adapters import wrf_saag
from forkairos.app import core, runner
from forkairos.provenance import md5
from forkairos.units import dewpoint_from_relative_humidity, relative_humidity_from_dewpoint, \
    saturation_vapour_pressure
from forkairos.writers import chm

from test_adapter_wrf_saag import DAY, archive, domain  # noqa: F401  (fixture)


def _ds():
    t = pd.date_range("2020-06-17 01:00", periods=4, freq="h")
    lat, lon = np.array([-33.6, -33.5]), np.array([-70.2, -70.1, -70.0])
    shape = (4, 2, 3)
    tas = np.full(shape, 260.0)
    hurs = np.full(shape, 80.0)
    hurs[0, 0, 0], hurs[1, 1, 2], hurs[2, 0, 1] = 144.0, 103.0, 100.0
    ps = np.full(shape, 60000.0)
    e = hurs / 100 * saturation_vapour_pressure(tas)
    huss = 0.622 * e / (ps - 0.378 * e)
    dims = ("time", "lat", "lon")
    ds = xr.Dataset({"tas": (dims, tas), "hurs": (dims, hurs), "ps": (dims, ps), "huss": (dims, huss),
                     "pr": (dims, np.full(shape, 1e-4)), "sfcWind": (dims, np.full(shape, 3.0)),
                     "sfcWindDir": (dims, np.full(shape, 270.0)), "rsds": (dims, np.full(shape, 100.0)),
                     "orog": (("lat", "lon"), np.full((2, 3), 3000.0))},
                    coords={"time": t, "lat": lat, "lon": lon})
    ds["tdps"] = dewpoint_from_relative_humidity(ds["tas"], ds["hurs"])
    for v in ds.data_vars:
        ds[v].attrs = {"units": {"tas": "K", "tdps": "K", "hurs": "%", "huss": "1", "ps": "Pa",
                                 "pr": "kg m-2 s-1", "sfcWind": "m s-1", "sfcWindDir": "degree",
                                 "rsds": "W m-2", "orog": "m"}[v]}
    ds["hurs"].attrs[schema.HISTORY_ATTR] = "derived: from Q2"
    return schema.finalize(ds, product="test")


def test_error_policy_changes_nothing():
    ds = _ds()
    prov = Provenance(product="test")
    assert humidity.apply_policy(ds, "error", prov) is ds
    assert prov.config["humidity_policy"] == {"policy": "error"}
    rep = schema.validate(ds)
    assert any("humidity policy 'clip'" in i.message for i in rep.errors if i.variable == "hurs")
    with pytest.raises(ValueError, match="Unknown humidity policy"):
        humidity.apply_policy(ds, "scale")


def test_clip_limits_and_keeps_humidity_consistent():
    ds = _ds()
    before = ds.copy(deep=True)
    prov = Provenance(product="test")
    out = humidity.apply_policy(ds, "clip", prov)
    xr.testing.assert_identical(ds, before)                      # the input is not modified
    mask = ds["hurs"] > 100
    assert int(mask.sum()) == 2 and float(out["hurs"].max()) == 100.0
    xr.testing.assert_equal(out["hurs"].where(~mask), ds["hurs"].where(~mask))   # the rest untouched
    for v in ("tas", "ps", "pr", "sfcWind", "rsds", "orog"):
        xr.testing.assert_identical(out[v], ds[v])
    # dew point and specific humidity agree with the limited relative humidity
    assert np.allclose(relative_humidity_from_dewpoint(out["tas"], out["tdps"]), out["hurs"], atol=1e-6)
    e = out["huss"] * out["ps"] / (0.622 + 0.378 * out["huss"])
    assert np.allclose(100 * e / saturation_vapour_pressure(out["tas"]), out["hurs"], atol=1e-6)
    assert float((out["tdps"] - out["tas"]).max()) <= 1e-9
    # recorded: history on each changed variable, and the provenance
    assert schema.history(out["hurs"])[0] == "derived: from Q2"
    for v in ("hurs", "tdps", "huss"):
        assert "humidity_clip" in schema.history_categories(out[v])
        assert out[v].attrs["units"] == ds[v].attrs["units"]
    assert "humidity_clip" not in schema.history_categories(out["tas"])
    rec = prov.config["humidity_policy"]
    assert rec["clipped"] == 2 and rec["above_105_before"] == 1 and rec["max_before"] == 144.0
    assert rec["changed"] == ["hurs", "tdps", "huss"]
    assert any("Humidity policy 'clip'" in n for n in prov.notes)
    assert schema.validate(out).errors == []


def test_clip_needs_what_it_recomputes():
    with pytest.raises(ValueError, match="ps"):
        humidity.apply_policy(_ds().drop_vars("ps"), "clip")
    out = humidity.apply_policy(_ds().drop_vars(["huss", "tdps"]), "clip")
    assert set(out.data_vars) == set(_ds().drop_vars(["huss", "tdps"]).data_vars)


def test_validation_and_intermediate_file_keep_the_product_values(tmp_path):
    ds = _ds()
    with pytest.raises(ValueError, match="humidity policy 'clip'"):
        io.write_intermediate(ds, tmp_path / "a.nc", Provenance(product="test"))
    rep = schema.validate(ds, humidity="clip")
    assert rep.errors == [] and any("kept as the product gives them" in i.message for i in rep.warnings)
    # below 0 is still an error with clip
    bad = ds.copy()
    bad["hurs"] = bad["hurs"].where(bad["hurs"] < 140, -5.0)
    assert any(i.variable == "hurs" for i in schema.validate(bad, humidity="clip").errors)
    p = io.write_intermediate(ds, tmp_path / "b.nc", Provenance(product="test"), humidity="clip")
    back = io.open_intermediate(p)
    assert float(back["hurs"].max()) == pytest.approx(144.0)
    rec = json.loads(p.with_name(p.name + ".json").read_text(encoding="utf-8"))
    assert rec["config"]["humidity_policy_intermediate"] == "clip"


def test_chm_writer_policy(tmp_path):
    ds = _ds()
    with pytest.raises(ValueError, match="humidity policy 'clip'"):
        chm.write(ds, tmp_path / "e.nc", Provenance(product="test"))
    prov = Provenance(product="test")
    p = chm.write(ds, tmp_path / "c.nc", prov, humidity="clip")
    with xr.open_dataset(p) as c:
        assert float(c["rh"].max()) == 100.0
        assert float(c["t"].max()) == pytest.approx(260.0 - 273.15)
    assert prov.config["humidity_policy"]["clipped"] == 2


@pytest.fixture
def wet_archive(archive):  # noqa: F811
    """Supersaturated Q2 in rows 4-5 (hurs ~160 % at 270 K and 800 hPa, falling as T2 rises) and a
    calm at hour 3 (U10 = V10 = 0: undefined direction)."""
    root, lat, lon = archive
    for k, t in enumerate(pd.date_range(DAY, periods=25, freq="h")):
        with netCDF4.Dataset(root / wrf_saag.hourly_path(t), "a") as nc:
            nc["Q2"][0, 4:6, :] = 0.006
            if k == 3:
                nc["U10"][0, :, :] = 0.0
    return root, lat, lon


def test_wrf_saag_app_path_with_both_policies(wet_archive, tmp_path, monkeypatch):
    root, lat, lon = wet_archive
    real = wrf_saag.fetch
    monkeypatch.setattr(wrf_saag, "fetch", lambda *a, **k: real(*a, **{**k, "root": root}))
    basin = gpd.GeoDataFrame(geometry=[box(*domain(lat, lon).bbox)], crs="EPSG:4326")
    want = ["tas", "hurs", "huss", "pr", "uas", "vas", "rsds", "rlds", "ps"]
    P = core.providers()["wrf_saag"]

    job = core.new_job(tmp_path / "e", P, basin, "t", 0.0, DAY, DAY, want, cache_root=tmp_path)
    assert runner.main([str(job)]) == 1
    err = core.read_job(job)["error"]
    assert "hurs" in err and "humidity policy 'clip'" in err

    job = core.new_job(tmp_path / "c", P, basin, "t", 0.0, DAY, DAY, want, cache_root=tmp_path, humidity="clip")
    assert json.loads((job / "job.json").read_text())["humidity"] == "clip"
    assert runner.main([str(job)]) == 0, core.read_job(job).get("error")
    result = core.read_job(job)["result"]
    ds, record = core.open_result(result, strict=True)
    st = core.humidity_status(ds, record)
    assert st["above_105"] > 0 and st["max"] > 140 and st["download_policy"] == "clip"
    assert any("kept as the product gives them" in n for n in record["notes"])
    before = md5(result)

    with pytest.raises(ValueError, match="humidity policy 'clip'"):
        core.export_chm(result, grid=0.02)
    with pytest.raises(ValueError, match="undefined wind directions"):
        core.export_chm(result, grid=0.02, humidity="clip")
    out, notes = core.export_chm(result, grid=0.02, humidity="clip", undefined_direction="persist")
    assert md5(result) == before                                  # the result keeps the product's values
    with xr.open_dataset(out) as c:
        assert float(c["rh"].max()) == pytest.approx(100.0) and float(c["rh"].min()) > 0
    assert any("Humidity policy 'clip'" in n for n in notes)
    assert any("undefined directions" in n for n in notes)
    rec = json.loads(out.with_name(out.name + ".json").read_text(encoding="utf-8"))
    assert rec["config"]["humidity_policy"]["clipped"] > 0
    assert rec["config"]["humidity_policy_intermediate"] == "clip"


def test_ui_offers_the_policies(wet_archive, tmp_path, monkeypatch):
    st_testing = pytest.importorskip("streamlit.testing.v1")
    from forkairos.adapters import cr2met
    root, lat, lon = wet_archive
    monkeypatch.setattr(cr2met, "availability", lambda v, var: ["1959-02", "2026-12"])
    real = wrf_saag.fetch
    monkeypatch.setattr(wrf_saag, "fetch", lambda *a, **k: real(*a, **{**k, "root": root}))
    basin = gpd.GeoDataFrame(geometry=[box(*domain(lat, lon).bbox)], crs="EPSG:4326")
    job = core.new_job(tmp_path, core.providers()["wrf_saag"], basin, "t", 0.0, DAY, DAY,
                       ["tas", "hurs", "pr", "uas", "vas", "rsds", "rlds", "ps"], cache_root=tmp_path,
                       humidity="clip")
    assert runner.main([str(job)]) == 0
    result = core.read_job(job)["result"]
    from pathlib import Path
    at = st_testing.AppTest.from_file(str(Path(core.__file__).with_name("ui.py")), default_timeout=120)
    at.run()
    at.sidebar.text_input[0].set_value(str(tmp_path)).run()
    next(s for s in at.sidebar.selectbox if s.label == "Producto").set_value("wrf_saag").run()
    assert not at.exception, at.exception
    assert any(r.label == "Humedad relativa sobre la saturación" for r in at.radio)
    at.session_state["result"] = (str(result), *core.open_result(result))
    at.run()
    assert not at.exception, at.exception
    h = next(r for r in at.radio if r.label == "Humedad sobre la saturación")
    assert h.value == "clip"                                     # the policy of the download
    assert any(r.label == "Dirección del viento indefinida (calma)" for r in at.radio)
    assert any("sobre 100 %" in w.value for w in at.warning)
    assert not any("outside the accepted range" in e.value for e in at.error)


def test_preserve_keeps_the_product_values_and_records_them(tmp_path):
    ds = _ds()
    before = ds.copy(deep=True)
    prov = Provenance(product="test")
    with pytest.warns(humidity.SupersaturationWarning, match="kept as the product gives it"):
        out = humidity.apply_policy(ds, "preserve", prov)
    xr.testing.assert_identical(out, before)                     # nothing changed, nothing recomputed
    rec = prov.config["humidity_policy"]
    assert rec["policy"] == "preserve" and rec["above_100"] == 2 and rec["above_105"] == 1
    assert rec["max"] == 144.0 and rec["consistent"]
    assert set(rec["consistency_max_difference_pct"]) == {"huss", "tdps"}
    assert all(v < 1e-6 for v in rec["consistency_max_difference_pct"].values())
    assert any("Humidity policy 'preserve'" in n for n in prov.notes)
    rep = schema.validate(ds, humidity="preserve")
    assert rep.errors == [] and any("'preserve'" in i.message for i in rep.warnings)
    p = io.write_intermediate(ds, tmp_path / "i.nc", Provenance(product="test"), humidity="preserve")
    assert float(io.open_intermediate(p)["hurs"].max()) == pytest.approx(144.0)
    prov = Provenance(product="test")
    with pytest.warns(humidity.SupersaturationWarning):
        c = chm.write(ds, tmp_path / "p.nc", prov, humidity="preserve")
    with xr.open_dataset(c) as f:
        assert float(f["rh"].max()) == pytest.approx(144.0)
    assert prov.config["humidity_policy"]["above_100"] == 2


def test_preserve_reports_an_inconsistent_product():
    ds = _ds()
    ds["tdps"] = ds["tdps"] - 2.0                                   # dew point not from the same humidity
    prov = Provenance(product="test")
    with pytest.warns(humidity.SupersaturationWarning, match="disagrees"):
        out = humidity.apply_policy(ds, "preserve", prov)
    assert out is ds and not prov.config["humidity_policy"]["consistent"]


def test_preserve_without_supersaturation_warns_nothing(recwarn):
    ds = _ds()
    ds["hurs"] = ds["hurs"].clip(max=90.0)
    ds = ds.drop_vars(["huss", "tdps"])
    prov = Provenance(product="test")
    assert humidity.apply_policy(ds, "preserve", prov) is ds
    assert prov.config["humidity_policy"]["above_100"] == 0
    assert not [w for w in recwarn if issubclass(w.category, humidity.SupersaturationWarning)]


def test_preserve_in_the_app_path_and_cli(wet_archive, tmp_path, monkeypatch):
    root, lat, lon = wet_archive
    real = wrf_saag.fetch
    monkeypatch.setattr(wrf_saag, "fetch", lambda *a, **k: real(*a, **{**k, "root": root}))
    basin = gpd.GeoDataFrame(geometry=[box(*domain(lat, lon).bbox)], crs="EPSG:4326")
    P = core.providers()["wrf_saag"]
    job = core.new_job(tmp_path / "p", P, basin, "t", 0.0, DAY, DAY,
                       ["tas", "hurs", "huss", "pr", "uas", "vas", "rsds", "rlds", "ps"], cache_root=tmp_path,
                       humidity="preserve")
    assert runner.main([str(job)]) == 0, core.read_job(job).get("error")
    result = core.read_job(job)["result"]
    ds, record = core.open_result(result, strict=True)
    assert core.humidity_status(ds, record)["download_policy"] == "preserve"
    with pytest.warns(humidity.SupersaturationWarning):
        out, notes = core.export_chm(result, grid=0.02, humidity="preserve", undefined_direction="persist")
    with xr.open_dataset(out) as c:
        assert float(c["rh"].max()) > 140
    rec = json.loads(out.with_name(out.name + ".json").read_text(encoding="utf-8"))
    assert rec["config"]["humidity_policy"]["policy"] == "preserve"
    assert "preserve" in core.HUMIDITY_OPTIONS
    from forkairos import cli
    with pytest.raises(SystemExit):
        cli.main(["fetch", "wrf_saag", "--bbox", "-70", "-34", "-69", "-33", "--start", DAY, "--end", DAY,
                  "--humidity", "keep"])
