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


# --------------------------------------------------------------------------- negative Q2

def _q(values):
    t = pd.date_range("2020-06-13", periods=len(values), freq="h")
    a = np.full((len(values), 2, 2), 0.003)
    a[:, 0, 0] = values
    return xr.DataArray(a, dims=("time", "south_north", "west_east"), coords={"time": t})


def test_treat_negative_policies():
    q = _q([0.002, -0.001, -0.0005, 0.004, 0.003, -0.0002])
    same, rec = humidity.treat_negative(q, "error")
    assert same is q and rec["negative"] == 3 and rec["hours"] == 3 and rec["cells"] == 1
    z, rec = humidity.treat_negative(q, "clip_zero")
    assert float(z.min()) == 0.0 and rec["changed"] == 3 and float(q.min()) < 0       # input untouched
    with pytest.raises(ValueError, match="period edge: 1"):                          # the last hour has no "after"
        humidity.treat_negative(q, "interpolate")
    q = _q([0.002, -0.001, -0.0005, 0.005, 0.003])
    f, rec = humidity.treat_negative(q, "interpolate", max_gap=3)
    assert np.allclose(f.values[1:3, 0, 0], [0.003, 0.004])                          # linear between 0.002 and 0.005
    assert np.array_equal(f.values[:, 1:, :], q.values[:, 1:, :]) and rec["changed"] == 2
    assert rec["changes"][0] == {"time": "2020-06-13T01:00:00.000000000", "cell": [0, 0], "before": -0.001,
                                 "after": pytest.approx(0.003)}
    with pytest.raises(ValueError, match="longest 2 h, max_gap 1 h"):
        humidity.treat_negative(q, "interpolate", max_gap=1)
    with pytest.raises(ValueError, match="Unknown negative-humidity policy"):
        humidity.treat_negative(q, "drop")


@pytest.fixture
def negative_archive(archive):  # noqa: F811
    """Q2 negative at cell (3, 3) for 2 hours and at cell (5, 2) for 5 hours, as in WRF-SAAG."""
    root, lat, lon = archive
    for k, t in enumerate(pd.date_range(DAY, periods=25, freq="h")):
        with netCDF4.Dataset(root / wrf_saag.hourly_path(t), "a") as nc:
            if k in (6, 7):
                nc["Q2"][0, 3, 3] = -0.0012
            if 10 <= k <= 14:
                nc["Q2"][0, 5, 2] = -0.0004
            if k == 8:                                   # positive but almost no vapour, and none at all
                nc["Q2"][0, 2, 4] = 1.05e-10
                nc["Q2"][0, 2, 5] = 0.0
    return root, lat, lon


def test_negative_q2_through_the_app_path(negative_archive, tmp_path, monkeypatch):
    root, lat, lon = negative_archive
    real = wrf_saag.fetch
    monkeypatch.setattr(wrf_saag, "fetch", lambda *a, **k: real(*a, **{**k, "root": root}))
    basin = gpd.GeoDataFrame(geometry=[box(*domain(lat, lon).bbox)], crs="EPSG:4326")
    want = ["tas", "hurs", "huss", "pr", "uas", "vas", "rsds", "rlds", "ps"]
    P = core.providers()["wrf_saag"]

    def run(name, **k):
        job = core.new_job(tmp_path / name, P, basin, "t", 0.0, DAY, DAY, want, cache_root=tmp_path,
                           humidity="clip", **k)
        code = runner.main([str(job)])
        return code, core.read_job(job)

    code, st = run("e")
    assert code == 1 and "'clip_zero' and 'interpolate'" in st["error"]
    cache = sorted((tmp_path / ".cache_wrf_saag").glob("saag_2*.nc"))
    before = {p.name: md5(p) for p in cache}
    code, st = run("i", negative_humidity="interpolate")                 # the 5-hour run is too long
    assert code == 1 and "cannot be interpolated" in st["error"] and "longest 5 h" in st["error"]
    code, st = run("i6", negative_humidity="interpolate", max_gap_h=6)
    assert code == 0, st.get("error")
    ds, rec = core.open_result(st["result"], strict=True)
    neg = rec["config"]["negative_humidity"]
    assert neg["negative"] == 7 and neg["changed"] == 7 and neg["after_min"] > 0
    assert "humidity_negative" in schema.history_categories(ds["huss"])
    assert "humidity_negative" in schema.history_categories(ds["hurs"])
    assert float(ds["huss"].min()) == 0.0 and float(ds["hurs"].min()) == 0.0    # the product's zero, kept
    assert "tdps" not in ds                                # not derived for WRF-SAAG (CHM does not use it)
    assert any("tdps not derived" in n for n in rec["notes"])
    # the tiny positive value is not changed (huss = Q2 / (1 + Q2))
    assert bool(np.isclose(ds["huss"].values, 1.05e-10 / (1 + 1.05e-10), rtol=1e-5, atol=0).any())
    code, st = run("z", negative_humidity="clip_zero")
    z_ok = code == 0
    if z_ok:
        dz, rz = core.open_result(st["result"], strict=True)
        assert float(dz["huss"].min()) == 0.0 and rz["config"]["negative_humidity"]["changed"] == 7
    else:                                                              # dew point of dry air below the valid range
        assert "tdps" in st["error"]
    assert {p.name: md5(p) for p in cache} == before                      # the cache keeps the product's values
    with pytest.raises(ValueError, match="negative-humidity policy"):
        core.new_job(tmp_path / "x", P, basin, "t", 0.0, DAY, DAY, want, cache_root=tmp_path,
                     negative_humidity="mean")


# --------------------------------------------------------------------------- rh basis for CHM

def test_meteoio_saturation_matches_the_compiled_library():
    # values returned by mio::Atmosphere::vaporSaturationPressure of MeteoIO 2.8.0 (the library of
    # CHM 1.5.4 on NLHPC), called through ctypes on 30-dic-2026
    lib = {10.0: 1229.008, 1.0: 657.235, 0.01: 611.730, 0.0: 611.226, -0.01: 610.722, -5.0: 401.607,
           -10.0: 259.574, -20.0: 102.806, -30.0: 37.637}
    for tc, es in lib.items():
        assert float(chm.meteoio_saturation(tc + 273.15)) == pytest.approx(es, abs=2e-3)


def test_rh_basis_meteoio_keeps_the_vapour_pressure(tmp_path):
    ds = _ds()                                    # tas 260 K
    prov = Provenance(product="test")
    p = chm.write(ds, tmp_path / "m.nc", prov, humidity="clip", rh_basis="meteoio")
    w = chm.write(ds, tmp_path / "w.nc", Provenance(product="test"), humidity="clip")
    with xr.open_dataset(p) as m, xr.open_dataset(w) as c:
        e_chm = m["rh"].values / 100 * chm.meteoio_saturation(m["t"].values + 273.15)
        e_fk = c["rh"].values / 100 * saturation_vapour_pressure(c["t"].values + 273.15)
        assert np.allclose(e_chm, e_fk, rtol=1e-9)
        assert float(m["rh"].max()) > 100                 # saturated over water is above 100 % over ice
    rec = prov.config["rh_basis"]
    assert rec["basis"] == "meteoio" and rec["factor_min"] > 1 and rec["above_100_after"] > 0
    with pytest.raises(ValueError, match="rh_basis"):
        chm.write(ds, tmp_path / "x.nc", Provenance(product="test"), humidity="clip", rh_basis="ice")


def test_dew_point_of_dry_air():
    from forkairos.units import dewpoint_from_relative_humidity as td
    t = xr.DataArray([260.0, 260.0, 260.0])
    out = td(t, xr.DataArray([0.0, 1e-6, 50.0]))
    assert np.isnan(out[0]) and float(out[1]) < 173.0 and 245 < float(out[2]) < 255   # undefined, very low, ordinary
    assert np.isnan(td(260.0, 0.0)) and np.isfinite(td(260.0, 10.0))


def test_fill_forward_backward_without_bottleneck():
    """Same as xarray's ffill().bfill(), which needs bottleneck (absent on NLHPC)."""
    from forkairos.units import fill_forward_backward
    rng = np.random.default_rng(3)
    a = rng.uniform(0, 360, (3, 9, 4))
    a[rng.random(a.shape) < 0.4] = np.nan
    a[1, :, 2] = np.nan                                  # a cell with no defined value
    a[0, :3, 0] = np.nan                                 # leading gap: the next value
    da = xr.DataArray(a, dims=("y", "time", "x"))
    got = fill_forward_backward(da, "time")
    exp = np.empty_like(a)
    for i in range(3):
        for k in range(4):
            s = pd.Series(a[i, :, k]).ffill().bfill().to_numpy()
            exp[i, :, k] = s
    np.testing.assert_array_equal(got.values, exp)
    assert got.dims == da.dims and np.isnan(got.values[1, :, 2]).all()
