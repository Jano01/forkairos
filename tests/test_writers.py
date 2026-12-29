import glob
import json
import os
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pytest
import xarray as xr

from forkairos import Provenance
from forkairos.adapters import local
from forkairos.scaling import ScalingOptions, Target, downscale
from forkairos.writers import chm, musa
from test_adapter_local import HRES, chm14_file
from test_scaling import source, write_dem

CHM_VARS = ["t", "rh", "p", "u", "vw_dir", "press", "Qsi", "t_lapse_rate"]


# ----------------------------------------------------------------------------- CHM
def test_chm_round_trip_synthetic(tmp_path):
    """CHM 1.4 file -> forkairos -> CHM 1.5 CF keeps every value (SnowDA7 conversion)."""
    src_path = chm14_file(tmp_path / "f.nc")
    f = local.fetch(src_path, "hres_mbcn_courard")
    out = chm.write(f.ds, tmp_path / "chm.nc", f.provenance)
    a, b = xr.open_dataset(src_path), xr.open_dataset(out)
    assert b["t"].dims == ("time", "latitude", "longitude")
    for v in CHM_VARS:
        np.testing.assert_allclose(b[v].values, a[v].values, rtol=0, atol=1e-9, err_msg=v)
    np.testing.assert_allclose(b["z"].values, a["HGT_P0_L1_GST"].values, atol=1e-9)
    assert b["press"].attrs["units"] == "Pa"
    assert b["u"].attrs["standard_name"] == "wind_speed"
    assert b["p"].attrs["standard_name"] == "precipitation_amount"
    assert all(str(b[v].attrs["units"]).isascii() for v in b.data_vars)
    assert Path(str(out) + ".json").exists()


def test_chm_precipitation_is_per_step(tmp_path):
    """CHM divides p by its dt (the forcing step): a 3-hourly product needs mm per 3 h."""
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    ds = f.ds.isel(time=slice(0, None, 3))
    ds = ds.assign_coords(time=ds.indexes["time"])            # 3-hourly time axis
    for k in ("time_coverage_start", "time_coverage_end", "time_coverage_resolution"):
        ds.attrs.pop(k)                                       # resampled: the hourly coverage no longer holds
    out = xr.open_dataset(chm.write(ds, tmp_path / "chm3.nc", f.provenance))
    np.testing.assert_allclose(out["p"].values, ds["pr"].values * 10800.0)
    assert out["p"].attrs["units"] == "mm"
    assert any("dt = 10800" in n for n in f.provenance.notes)
    bad = xr.concat([ds.isel(time=slice(0, 2)), f.ds.isel(time=[7])], dim="time")
    with pytest.raises(ValueError, match="Irregular time step"):
        chm.write(bad, tmp_path / "bad.nc", f.provenance)


def test_chm_needs_latlon_grid(tmp_path, north_plane_dem):
    ds, prov = _scaled(north_plane_dem)
    with pytest.raises(ValueError, match="lat-lon"):
        chm.write(ds, tmp_path / "x.nc", prov)


def test_chm_constant_lapse_rate_when_product_has_none(tmp_path):
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard", variables=[
        "tas", "hurs", "pr", "sfcWind", "sfcWindDir", "ps", "rsds"])
    out = chm.write(f.ds, tmp_path / "chm.nc", f.provenance, lapse_rate=0.0065)
    assert float(xr.open_dataset(out)["t_lapse_rate"].max()) == pytest.approx(0.0065)


@pytest.mark.skipif(not HRES.exists(), reason="HRES-MBCn file not on this machine")
def test_chm_round_trip_real_hres(tmp_path):
    f = local.fetch(HRES, "hres_mbcn_courard", start="2020-07-01", end="2020-07-03")
    out = chm.write(f.ds, tmp_path / "chm.nc", f.provenance)
    b = xr.open_dataset(out)
    # the days 1-3 July are the stamps 1-Jul 01:00 .. 4-Jul 00:00 (fluxes end at their stamp)
    a = xr.open_dataset(HRES).sel(datetime=slice("2020-07-01T01:00", "2020-07-04T00:00"))
    for v in CHM_VARS:
        ref = a[v].values
        if v == "Qsi":                  # tiny negatives set to 0 by the adapter (recorded)
            ref = np.where((ref < 0) & (ref >= -5), 0.0, ref)
        np.testing.assert_allclose(b[v].values, ref, atol=1e-9, err_msg=v)


# ----------------------------------------------------------------------------- MuSA
@pytest.fixture
def north_plane_dem(tmp_path):
    rows = np.arange(60)[:, None]
    return write_dem(tmp_path / "plane.tif", 3000.0 + 20.0 * rows + 0 * np.arange(60)[None, :])


def _scaled(dem, times=72):
    src = source(times=times, orog=3500.0)
    src = src.assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    return downscale(src, tg, ScalingOptions(ratio_min=1.0), provenance=Provenance("synthetic"))


def test_musa_files_read_like_musa(tmp_path, north_plane_dem):
    ds, prov = _scaled(north_plane_dem)
    files = musa.write(ds, tmp_path / "Forcing", prov, freq="D", dem_path=tmp_path / "DEM" / "DEM.nc")
    assert len(files) == 3          # 72 h stamped from 01:00 are the intervals of 3 days
    # emulate MuSA internal_fns.nc_array_forcing
    found = sorted(glob.glob(os.path.join(tmp_path / "Forcing", "*.nc")))
    assert [Path(f).name for f in found] == [f.name for f in files]
    i, j = 3, 7
    for musa_name, canon in (("SW", "rsds"), ("LW", "rlds"), ("PRECC", "pr"), ("TEMP", "tas"),
                             ("RH", "hurs"), ("UA", "sfcWind"), ("PRESS", "ps")):
        series = []
        for f in found:
            with nc.Dataset(f) as d:
                assert d.variables[musa_name].dimensions == ("time", "northing", "easting")
                series.extend(d.variables[musa_name][:, i, j])
        np.testing.assert_allclose(series, ds[canon].values[:, i, j], rtol=1e-6, err_msg=musa_name)
    with nc.Dataset(found[0]) as d:
        assert d.variables["time"].units.startswith("seconds since 1970-01-01")
        assert d.variables["TEMP"].units == "K" and d.variables["PRECC"].units == "kg m-2 s-1"
        assert d.variables["northing"][0] > d.variables["northing"][-1]   # north-up, as MuSA's example
    dem = xr.open_dataset(tmp_path / "DEM" / "DEM.nc")
    np.testing.assert_allclose(dem["DEM"].values, ds["orog"].values)
    rec = json.loads((tmp_path / "Forcing.json").read_text(encoding="utf-8"))
    assert rec["config"]["writer"]["date_ini"] == "2020-07-01 01:00"
    assert len(rec["config"]["writer"]["files"]) == 3


def test_musa_monthly_default(tmp_path, north_plane_dem):
    ds, prov = _scaled(north_plane_dem)
    assert len(musa.write(ds, tmp_path / "F", prov)) == 1


def test_musa_refuses_folder_with_other_nc(tmp_path, north_plane_dem):
    ds, prov = _scaled(north_plane_dem)
    (tmp_path / "F").mkdir()
    (tmp_path / "F" / "other.nc").write_bytes(b"x")
    with pytest.raises(FileExistsError):
        musa.write(ds, tmp_path / "F", prov)


def test_musa_refuses_dem_inside_forcing_folder(tmp_path, north_plane_dem):
    ds, prov = _scaled(north_plane_dem)
    with pytest.raises(ValueError, match="dem_path"):
        musa.write(ds, tmp_path / "F", prov, dem_path=tmp_path / "F" / "DEM.nc")


def test_musa_requires_longwave(tmp_path, north_plane_dem):
    ds, prov = _scaled(north_plane_dem)
    with pytest.raises(ValueError, match="rlds"):
        musa.write(ds.drop_vars("rlds"), tmp_path / "F", prov)


def test_musa_needs_projected_grid(tmp_path):
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    ds = f.ds.copy()
    ds["rlds"] = xr.full_like(ds["tas"], 250.0)
    ds["rlds"].attrs = {"units": "W m-2", "standard_name": "surface_downwelling_longwave_flux_in_air"}
    with pytest.raises(ValueError, match="projected grid"):
        musa.write(ds, tmp_path / "F", f.provenance)


def test_chm_undefined_wind_direction_needs_a_policy(tmp_path):
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    ds = f.ds.copy()
    ds["sfcWindDir"] = ds["sfcWindDir"].where(ds["time"] != ds["time"][5])      # one calm step
    with pytest.raises(ValueError, match="undefined wind directions"):
        chm.write(ds, tmp_path / "a.nc", f.provenance)
    out = xr.open_dataset(chm.write(ds, tmp_path / "b.nc", f.provenance, undefined_direction="persist"))
    np.testing.assert_allclose(out["vw_dir"].isel(time=5), ds["sfcWindDir"].isel(time=4))
    assert any("set to the last defined direction" in n for n in f.provenance.notes)
    out = xr.open_dataset(chm.write(ds, tmp_path / "c.nc", f.provenance, undefined_direction=0.0))
    assert float(abs(out["vw_dir"].isel(time=5)).max()) == 0.0
