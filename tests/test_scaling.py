from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import Domain, schema, validate
from forkairos.scaling import ScalingOptions, Target, downscale, methods, plan, solar

DEM = Path("C:/Users/Acer/Desktop/Fase0_Revision-Espacial/fase0_escala/datos/dem/Raster_AP_ElYeso_32719.tif")
HRES = Path("C:/Users/Acer/Documents/Tesis/Forcings/forz_ECMWF_ElYeso.nc")


# ----------------------------------------------------------------------------- fixtures
def write_dem(path, z, x0=400000.0, y0=6290000.0, res=100.0):
    import rasterio
    from rasterio.transform import from_origin
    with rasterio.open(path, "w", driver="GTiff", height=z.shape[0], width=z.shape[1], count=1,
                       dtype="float32", crs="EPSG:32719", transform=from_origin(x0, y0, res, res)) as dst:
        dst.write(z.astype("float32"), 1)
    return path


@pytest.fixture
def north_plane_dem(tmp_path):
    """Plane rising towards the south (faces north) with a 20 % slope, 6 x 6 km."""
    rows = np.arange(60)[:, None]
    z = 3000.0 + 0.2 * 100.0 * rows + 0 * np.arange(60)[None, :]
    return write_dem(tmp_path / "plane.tif", z)


def source(times=48, orog=3000.0, lapse=None, with_rlds=True):
    time = pd.date_range("2020-07-01 01:00", periods=times, freq="1h")
    lat = np.array([-33.70, -33.60, -33.50])
    lon = np.array([-70.20, -70.10, -70.00])
    sh = (times, 3, 3)
    hour = time.hour.to_numpy()[:, None, None]
    sun = np.clip(np.sin((hour - 11) / 12 * np.pi), 0, None)
    data = {
        "tas": 268.0 + 5 * sun + np.zeros(sh),
        "hurs": np.full(sh, 60.0),
        "ps": np.full(sh, 70000.0),
        "pr": np.full(sh, 1e-4),
        "rsds": 500.0 * sun + np.zeros(sh),
        "uas": np.full(sh, 3.0), "vas": np.full(sh, -4.0), "sfcWind": np.full(sh, 5.0),
    }
    if with_rlds:
        data["rlds"] = np.full(sh, 230.0)
    if lapse is not None:
        data["tas_lapse_rate"] = np.full(sh, lapse)
    ds = xr.Dataset({k: (("time", "lat", "lon"), v) for k, v in data.items()},
                    coords={"time": time, "lat": lat, "lon": lon})
    ds["orog"] = (("lat", "lon"), np.full((3, 3), orog))
    return schema.finalize(ds, product="synthetic")


# ----------------------------------------------------------------------------- solar
def test_sun_due_north_at_noon_in_santiago():
    # solar noon at 70.1 W on 20-Mar: 12:00 + 4 min/deg * 70.1 - EoT (about -7.5 min) = ~16:48 UTC.
    # In the southern hemisphere the sun is then due north.
    times = pd.DatetimeIndex(["2020-03-20 16:48"])
    zen, az = solar.position(times, [-33.6], [-70.1])
    assert np.degrees(zen[0, 0]) == pytest.approx(33.6, abs=1.0)    # equinox: zenith ~ |lat|
    assert min(np.degrees(az[0, 0]), 360 - np.degrees(az[0, 0])) < 1.5


def test_sun_rises_in_the_east():
    zen, az = solar.position(pd.DatetimeIndex(["2020-03-20 11:00"]), [-33.6], [-70.1])
    assert 60 < np.degrees(az[0, 0]) < 120


def test_night_has_no_toa():
    t = pd.DatetimeIndex(["2020-07-01 06:00"])   # ~02 local
    cosz, _, _ = solar.interval_mean_position(t, [-33.6], [-70.1])
    assert solar.toa_horizontal(t, cosz)[0, 0] == 0.0


# ----------------------------------------------------------------------------- methods
def test_lapse_rate_and_identity():
    assert methods.lapse_temperature(270.0, 3000.0, 4000.0, 0.0065) == pytest.approx(263.5)
    assert methods.lapse_temperature(270.0, 3000.0, 3000.0, 0.0065) == pytest.approx(270.0)


def test_hypsometric_pressure_drops_about_12_percent_per_km():
    p = methods.pressure_hypsometric(70000.0, 270.0, 263.5, 3000.0, 4000.0)
    assert 0.86 < p / 70000.0 < 0.89


def test_constant_q_humidity_identity_and_cooling():
    da = lambda v: xr.DataArray(v)
    same = methods.humidity_constant_q(da(60.0), da(270.0), da(70000.0), da(270.0), da(70000.0))
    assert float(same) == pytest.approx(60.0)
    up = methods.humidity_constant_q(da(60.0), da(270.0), da(70000.0), da(263.5), da(61600.0))
    assert float(up) > 60.0


def test_longwave_identity_without_altitude_change():
    da = lambda v: xr.DataArray(v)
    lw = methods.longwave_elevation(da(230.0), da(270.0), da(60.0), da(270.0), da(60.0), 1.0)
    assert float(lw) == pytest.approx(230.0)


def test_longwave_decreases_with_altitude():
    da = lambda v: xr.DataArray(v)
    lw = methods.longwave_elevation(da(230.0), da(270.0), da(60.0), da(263.5), da(70.0), 1.0)
    assert float(lw) < 230.0


def test_shortwave_flat_open_terrain_is_unchanged():
    da = lambda v: xr.DataArray(np.asarray(v, dtype=float))
    zen = da(np.radians(50.0))
    out = methods.shortwave_terrain(da(400.0), da(800.0), zen, da(0.0), da(0.0), da(0.0), da(0.0), da(1.0))
    assert float(out) == pytest.approx(400.0)


def test_shortwave_shaded_keeps_only_diffuse():
    da = lambda v: xr.DataArray(np.asarray(v, dtype=float))
    zen = da(np.radians(50.0))           # sun 40 deg high, horizon 45 deg in that direction
    out = methods.shortwave_terrain(da(400.0), da(800.0), zen, da(0.0), da(0.0), da(0.0),
                                    da(np.radians(45.0)), da(1.0))
    kt = 0.5
    fd = 0.9511 - 0.1604 * kt + 4.388 * kt ** 2 - 16.638 * kt ** 3 + 12.336 * kt ** 4
    assert float(out) == pytest.approx(400.0 * fd)


def test_precipitation_factor_is_bounded():
    f = methods.precipitation_factor(xr.DataArray(3000.0), xr.DataArray(5000.0), 0.08)
    assert float(f) == pytest.approx(1.5)


# ----------------------------------------------------------------------------- target
def test_target_from_dem_slope_aspect(north_plane_dem):
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    ds = tg.ds
    assert dict(ds.sizes) == {"y": 15, "x": 15, "azimuth": 16}
    assert np.degrees(float(ds["slope"].median())) == pytest.approx(np.degrees(np.arctan(0.2)), abs=0.5)
    asp = np.degrees(ds["aspect"].values)
    assert np.all((asp < 1) | (asp > 359))                    # faces north
    # uphill (south, az=180) the plane rises: horizon >= slope; downhill (north) open
    assert float(ds["horizon"].sel(azimuth=np.pi).median()) == pytest.approx(np.arctan(0.2), abs=0.02)
    assert float(ds["horizon"].sel(azimuth=0.0).max()) == 0.0
    assert -34 < float(ds["lat"].mean()) < -33


def test_target_bounds_must_fit_resolution(north_plane_dem):
    with pytest.raises(ValueError, match="whole number"):
        Target.from_dem(str(north_plane_dem), (401000, 6285000, 404050, 6288000), 200)


def test_target_outside_dem_fails(north_plane_dem):
    with pytest.raises(ValueError, match="does not cover"):
        Target.from_dem(str(north_plane_dem), (450000, 6285000, 451000, 6286000), 200)


# ----------------------------------------------------------------------------- plan / downscale
def test_chm_scales_nothing():
    tg = Target.from_points([-33.6], [-70.1], [4000.0])
    decisions, _ = plan(source(), tg, ScalingOptions(model="chm"))
    assert {d.method for d in decisions} == {"none"}


def test_same_altitude_points_only_interpolate():
    tg = Target.from_points([-33.6, -33.55], [-70.1, -70.05], [3010.0, 2990.0])
    decisions, diag = plan(source(), tg)
    m = {d.variable: d.method for d in decisions}
    assert diag["dz_p90_m"] < 50
    assert m["tas"] == m["hurs"] == m["ps"] == m["rlds"] == "interpolation"
    assert m["rsds"] == "interpolation"                  # points have no terrain


def test_precipitation_not_scaled_by_default():
    tg = Target.from_points([-33.6], [-70.1], [4200.0])
    m = {d.variable: d for d in plan(source(), tg)[0]}
    assert m["pr"].method == "interpolation" and "H-29" in m["pr"].reason


def test_missing_longwave_requires_a_decision():
    tg = Target.from_points([-33.6], [-70.1], [4200.0])
    with pytest.raises(ValueError, match="M2a-2"):
        downscale(source(with_rlds=False), tg)


def test_points_identity_at_source_altitude():
    src = source()
    tg = Target.from_points([-33.6], [-70.1], [3000.0])
    out, prov = downscale(src, tg)
    for v in ("tas", "hurs", "ps", "rlds", "pr", "sfcWind"):
        np.testing.assert_allclose(out[v].isel(point=0).values,
                                   src[v].sel(lat=-33.6, lon=-70.1).values, rtol=1e-9)
    assert len(prov.scaling) > 0


def test_points_above_source_are_colder_with_product_lapse_rate():
    src = source(lapse=0.0063)
    tg = Target.from_points([-33.6], [-70.1], [4000.0])
    out, prov = downscale(src, tg)
    diff = src["tas"].sel(lat=-33.6, lon=-70.1).values - out["tas"].isel(point=0).values
    np.testing.assert_allclose(diff, 6.3)
    tas = next(d for d in prov.scaling if d.variable == "tas")
    assert tas.parameters["lapse_rate"] == "product"
    assert np.all(out["ps"].values < 70000.0)


def test_grid_downscale_is_valid(north_plane_dem):
    src = source(orog=3500.0)
    src = src.assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    out, prov = downscale(src, tg, ScalingOptions(ratio_min=1.0))
    rep = validate(out, require=("tas", "hurs", "pr", "rsds", "rlds", "sfcWind", "ps"))
    assert rep.ok, str(rep)
    assert out["tas"].dims == ("time", "y", "x")
    m = {d.variable: d.method for d in prov.scaling}
    assert m["rsds"] == "terrain" and m["tas"] == "lapse_rate"


def test_crawford_duchon_longwave_in_range(north_plane_dem):
    src = source(orog=3500.0, with_rlds=False)
    src = src.assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    out, _ = downscale(src, tg, ScalingOptions(ratio_min=1.0, rlds_parameterization="crawford_duchon"))
    assert 100 < float(out["rlds"].min()) < float(out["rlds"].max()) < 400


@pytest.mark.skipif(not (DEM.exists() and HRES.exists()), reason="El Yeso data not on this machine")
def test_real_headwaters_200m():
    from forkairos.adapters import local
    d = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
    src = local.fetch(HRES, "hres_mbcn_courard", d, "2020-07-01", "2020-07-03").ds
    tg = Target.from_dem(str(DEM), (410000, 6281000, 420000, 6291000), 200)
    out, prov = downscale(src, tg, ScalingOptions(rlds_parameterization="crawford_duchon"))
    assert validate(out, require=("tas", "hurs", "pr", "rsds", "rlds", "sfcWind", "ps")).ok
    assert dict(out.sizes) == {"time": 72, "y": 50, "x": 50}


# ----------------------------------------------------------------------------- emissivity constants
def test_emissivity_constant_sets():
    T, H = xr.DataArray(263.15), xr.DataArray(70.0)
    k = float(methods.clear_sky_emissivity(T, H, "konzelmann"))
    g = float(methods.clear_sky_emissivity(T, H, "gubler"))
    e = 0.70 * float(methods.saturation_vapour_pressure(T))       # Pa
    assert k == pytest.approx(0.23 + 0.484 * (e / 263.15) ** (1 / 8))
    assert g == pytest.approx(0.23 + 0.43 * (e / 263.15) ** (1 / 5.7))
    assert 0.5 < g < k < 0.8                                        # Gubler lower in cold, dry air


def test_emissivity_choice_is_recorded_and_used():
    ds = source(orog=2500.0)
    t = Target.from_points(lat=[-33.6], lon=[-70.1], elevation=[3500.0])
    outs = {}
    for c in ("konzelmann", "gubler"):
        out, prov = downscale(ds, t, ScalingOptions(clear_sky_emissivity=c, rlds_method="auto"))
        d = {d.variable: d for d in prov.scaling}["rlds"]
        assert d.parameters["clear_sky_emissivity"] == c
        outs[c] = out["rlds"]
    assert not np.allclose(outs["konzelmann"], outs["gubler"])
    with pytest.raises(ValueError, match="clear_sky_emissivity"):
        plan(ds, t, ScalingOptions(clear_sky_emissivity="brutsaert"))


def test_lapse_rate_from_levels_skips_underground_levels():
    import xarray as xr
    from forkairos.scaling.methods import lapse_rate_from_levels
    plev = [70000.0, 60000.0, 50000.0]
    # level heights 3000 (below the 3500 m cell), 4200, 5600; temperatures for 6.5 K/km above
    zg = xr.DataArray(np.array([3000.0, 4200.0, 5600.0])[None, :, None, None] * np.ones((2, 3, 1, 2)),
                      dims=("time", "plev", "lat", "lon"), coords={"plev": plev})
    ta = 270.0 - 0.0065 * (zg - 4200.0)
    ta[:, 0] = 300.0                        # absurd underground value: must not be used
    orog = xr.DataArray([[3500.0, 5000.0]], dims=("lat", "lon"))
    lr, info = lapse_rate_from_levels(ta, zg, orog)
    assert lr.dims == ("time", "lat", "lon")
    assert float(lr[0, 0, 0]) == pytest.approx(0.0065)        # 600-500 hPa
    assert float(lr[0, 0, 1]) == pytest.approx(0.0065)        # only one level above 5000 m: fallback
    assert info["fallback_fraction"] == pytest.approx(0.5)
    ta2 = ta.copy(); ta2[:, 2] = ta2[:, 1] + 50.0              # strong inversion: clipped
    lr2, info2 = lapse_rate_from_levels(ta2, zg, orog)
    assert float(lr2[0, 0, 0]) == pytest.approx(-0.005) and info2["clipped_fraction"] == pytest.approx(0.5)


# ----------------------------------------------------------------------------- review fixes (29-dic-2026)
def test_sky_view_factor_of_tilted_surface():
    az = np.arange(16) * 2 * np.pi / 16
    for deg in (0.0, 20.0, 45.0):
        b = np.radians(deg)
        v = methods.sky_view_factor(np.zeros(16), np.array(b), np.array(0.7), az)
        assert float(v) == pytest.approx((1 + np.cos(b)) / 2, abs=1e-6)      # open slope
    h = np.full(16, np.radians(20.0))
    assert float(methods.sky_view_factor(h, np.array(0.0), np.array(0.0), az)) == \
        pytest.approx(np.cos(np.radians(20.0)) ** 2)                          # flat, uniform horizon


def test_beam_factor_flat_open_is_one_and_horizon_blocks():
    t = pd.date_range("2020-12-21 15:00", periods=3, freq="3h")            # around local noon
    flat = xr.DataArray(np.zeros((1, 1)), dims=("y", "x"))
    hz = xr.DataArray(np.zeros((16, 1, 1)), dims=("azimuth", "y", "x"))
    lat, lon = np.array([[-33.6]]), np.array([[-70.1]])
    beam, low = methods.interval_beam_factor(t, lat, lon, 10800.0, flat, flat, hz)
    day = low.values[:, 0, 0] < 1
    assert np.allclose(beam.values[day, 0, 0], 1.0)
    high = hz + np.radians(89.0)                                             # walls all around
    beam, _ = methods.interval_beam_factor(t, lat, lon, 10800.0, flat, flat, high)
    assert np.allclose(beam.values, 0.0)


def test_direction_of_a_null_vector_is_undefined():
    from forkairos.units import wind_direction
    u, v = xr.DataArray([3.0, 0.0, 1e-5, 0.02]), xr.DataArray([4.0, 0.0, 0.0, 0.0])
    d = wind_direction(u, v, speed=xr.DataArray([5.0, 5.0, 5.0, 5.0]))
    assert float(d[0]) == pytest.approx((270.0 - np.degrees(np.arctan2(4.0, 3.0))) % 360.0)
    assert d[1:].isnull().all()            # zero, ~zero, and 0.4 % of the 5 m/s mean speed


def test_downscaled_wind_keeps_speed_and_mean_vector_apart(north_plane_dem):
    src = source(orog=3500.0).assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    src["sfcWind"] = src["sfcWind"] * 1.3                                    # mean speed above |mean vector|
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    out, prov = downscale(src, tg)
    assert np.allclose(np.hypot(out["uas"], out["vas"]), 5.0)              # components not rescaled
    assert np.allclose(out["sfcWind"], 6.5)
    assert not validate(out).errors and not [w for w in validate(out).warnings if w.variable == "sfcWind"]
    assert "mean scalar speed" in {d.variable: d for d in prov.scaling}["sfcWind"].reason


def test_cancelling_components_give_an_undefined_direction():
    src = source(times=2)
    src["uas"][:, :, 0], src["uas"][:, :, 1:] = 5.0, -5.0                    # west cells east, the rest west
    src["vas"][:] = 0.0
    src["sfcWind"][:] = 5.0
    p = Target.from_points([-33.60], [-70.15], [3000.0])                    # halfway: the vector cancels
    out, prov = downscale(src, p)
    assert out["sfcWindDir"].isnull().all() and np.allclose(out["sfcWind"], 5.0)
    assert np.allclose(out["uas"], 0.0)
    assert {d.variable: d for d in prov.scaling}["sfcWindDir"].parameters["undefined_fraction"] == 1.0
    assert any("undefined directions" in w.message for w in validate(out).warnings)


def test_crawford_duchon_days_are_interval_starts():
    t = pd.date_range("2020-07-01 01:00", periods=48, freq="1h")
    rs = xr.DataArray(np.r_[np.full(24, 100.0), np.full(24, 300.0)], dims="time", coords={"time": t})
    toa = xr.DataArray(np.full(48, 400.0), dims="time", coords={"time": t})
    c = methods.cloud_fraction_crawford_duchon(rs, toa, xr.DataArray(0.0))
    # the step stamped 2-Jul 00:00 belongs to 1-Jul
    assert float(c.sel(time="2020-07-02 00:00")) == pytest.approx(float(c.sel(time="2020-07-01 12:00")))
    assert float(c.sel(time="2020-07-01 12:00")) == pytest.approx(1 - 100 / 300)
    assert float(c.sel(time="2020-07-02 12:00")) == pytest.approx(0.0)


def test_local_lapse_rate_needs_altitude_spread():
    src = source(orog=3000.0)
    with pytest.raises(ValueError, match="different altitudes"):
        methods.local_lapse_rate(src["tas"], src["orog"], ("lat", "lon"))


def test_levels_anchored_keeps_the_surface_signal():
    from test_pressure_levels import with_levels, points
    ds = with_levels(source(orog=3000.0))
    ds["tas"] = ds["tas"] * 0 + 270.0                       # 5 K colder than the levels at 3000 m
    out_l, _ = downscale(ds, points([3000.0, 4500.0]), ScalingOptions(lapse_rate="pressure_levels"))
    out_a, prov = downscale(ds, points([3000.0, 4500.0]), ScalingOptions(lapse_rate="levels_anchored"))
    assert np.allclose(out_a["tas"].isel(time=0), out_l["tas"].isel(time=0) - 5.0)
    assert {d.variable: d for d in prov.scaling}["tas"].method == "levels_anchored"


def test_vertical_corrections_do_not_need_a_resolution_ratio(north_plane_dem):
    """A product about as fine as the target can still differ by hundreds of metres."""
    src = source(orog=3500.0).assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    how = {d.variable: d for d in plan(src, tg, ScalingOptions(ratio_min=0.0))[0]}
    assert how["tas"].method == "lapse_rate"
    how = {d.variable: d for d in plan(src, tg, ScalingOptions(ratio_min=1e6))[0]}
    assert how["tas"].method == "interpolation"                              # the optional ratio still works


def test_longwave_terrain_correction_does_not_need_relief(north_plane_dem):
    """F08: a slope with almost no altitude difference to the product still gets the sky view
    correction of the longwave; the altitude correction stays off."""
    src = source(orog=3500.0).assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    opts = ScalingOptions(relief_min_m=5000.0, rlds_method="auto")          # altitude difference "small"
    decisions, diag = plan(src, tg, opts)
    how = {d.variable: d for d in decisions}
    assert how["tas"].method == "interpolation"
    assert how["rlds"].method == "terrain" and how["rsds"].method == "terrain"
    out, _ = downscale(src, tg, opts)
    expected = tg.ds["svf"] * src["rlds"].isel(lat=1, lon=1, time=0) + \
        (1 - tg.ds["svf"]) * methods.SIGMA * src["tas"].isel(lat=1, lon=1, time=0) ** 4
    np.testing.assert_allclose(out["rlds"].isel(time=0), expected, rtol=1e-6)
    assert "terrain_radiation: sky view factor" in schema.history(out["rlds"])[-1]
