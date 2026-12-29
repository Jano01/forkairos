import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import regrid, schema


def era5_like():
    lat = np.array([-33.25, -33.5, -33.75, -34.0])
    lon = np.array([-70.5, -70.25, -70.0, -69.75])
    time = pd.date_range("2020-07-01", periods=3, freq="h")
    rng = np.random.default_rng(1)
    shp = (3, 4, 4)
    ds = xr.Dataset({
        "pr": (("time", "lat", "lon"), rng.uniform(0, 1e-3, shp)),
        "tas": (("time", "lat", "lon"), 265 + rng.normal(0, 2, shp)),
        "hurs": (("time", "lat", "lon"), rng.uniform(40, 95, shp)),
        "uas": (("time", "lat", "lon"), rng.normal(0, 3, shp)),
        "vas": (("time", "lat", "lon"), rng.normal(0, 3, shp)),
        "orog": (("lat", "lon"), rng.uniform(2500, 4500, (4, 4))),
        "ta": (("time", "plev", "lat", "lon"), 250 + rng.normal(0, 1, (3, 2, 4, 4))),
    }, coords={"time": time, "lat": lat, "lon": lon, "plev": [70000.0, 60000.0]})
    from forkairos.adapters import base
    return schema.finalize(base.complete_derived(ds), product="test")


def test_cr2met_axes_inside_the_source_domain():
    lat, lon = regrid.target_axes(era5_like(), regrid.GRIDS["cr2met"])
    # source domain -34.125 .. -33.125: the CR2MET cells (edges on multiples of 0.05) fully
    # inside go from -34.10 to -33.15, 19 cells, centres -34.075 .. -33.175
    assert len(lat) == 19 and len(lon) == 19
    assert lat[0] == pytest.approx(-34.075) and lat[-1] == pytest.approx(-33.175)
    assert np.allclose((lat * 20) % 1, 0.5) and np.allclose((lon * 20) % 1, 0.5)
    assert lat.min() > -34.125 and lat.max() < -33.125


def test_regrid_conserves_precipitation_and_keeps_the_rest():
    ds = era5_like()
    out = regrid.regrid(ds, "cr2met")
    assert out.sizes["lat"] == 19 and out.sizes["lon"] == 19 and out.sizes["plev"] == 2
    # the target covers 19/20 of each axis of the source: compare over the same area
    sin = lambda x: np.sin(np.radians(x))
    def mean_over(da, lat_lo, lat_hi, lon_lo, lon_hi):
        wl = regrid._overlap(regrid._edges(da["lat"].values), np.array([lat_lo, lat_hi]), sin)[0]
        wo = regrid._overlap(regrid._edges(da["lon"].values), np.array([lon_lo, lon_hi]))[0]
        w = np.outer(wl, wo)
        return (da.transpose("time", "lat", "lon").values * w).sum((1, 2)) / w.sum()
    box = (-34.10, -33.15, -70.60, -69.65)
    assert np.allclose(mean_over(out["pr"], *box), mean_over(ds["pr"].sortby("lat"), *box), rtol=1e-12)
    # the target cell entirely inside one source cell takes its value
    assert float(out["pr"].sel(lat=-33.475, lon=-70.225).isel(time=0)) == pytest.approx(
        float(ds["pr"].sel(lat=-33.5, lon=-70.25).isel(time=0)))
    # bilinear: a target centre gets the bilinear value of the source at that point
    assert float(out["orog"].sel(lat=-33.525, lon=-70.225)) == pytest.approx(
        float(ds["orog"].sortby("lat").interp(lat=-33.525, lon=-70.225)))
    # wind recomputed from the interpolated components
    spd = np.hypot(out["uas"], out["vas"])          # magnitude of the mean vector
    assert (out["sfcWind"] >= spd - 1e-9).all()      # mean scalar speed, interpolated itself, never below it
    assert "regridded_to" in out.attrs and schema.validate(out).ok


def test_regrid_custom_spacing_and_errors():
    ds = era5_like()
    out = regrid.regrid(ds, regrid.LatLonGrid(0.1))
    assert out.sizes["lat"] == 9
    with pytest.raises(ValueError, match="No 5.0 degree"):
        regrid.regrid(ds, regrid.LatLonGrid(5.0))
