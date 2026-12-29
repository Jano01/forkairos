"""F11: CF metadata on writing (bounds, grid mapping, heights, tilted surface), removed on reading."""
import os
import subprocess

import numpy as np
import pytest
import pandas as pd
import xarray as xr

from forkairos import io, schema
from forkairos.provenance import Provenance
from forkairos.scaling import ScalingOptions, Target, downscale

from test_scaling import north_plane_dem, source  # noqa: F401  (fixture)


def _with_period(ds, step="PT1H"):
    t = pd.DatetimeIndex(ds["time"].values)
    h = int(step[2:-1])
    return ds.assign_attrs(time_coverage_start=str(t[0] - pd.Timedelta(hours=h)),
                           time_coverage_end=str(t[-1]), time_coverage_resolution=step)


def test_geographic_file_has_bounds_and_heights(tmp_path):
    ds = _with_period(source(times=24)).assign_attrs({schema.HEIGHTS_ATTR: "2 10"})
    p = io.write_intermediate(ds, tmp_path / "g.nc", Provenance(product="synthetic"))
    raw = xr.open_dataset(p, decode_coords=False)
    assert raw["time"].attrs["bounds"] == "time_bnds"
    tb = xr.open_dataset(p)["time_bnds"].values
    assert (tb[:, 1] == ds["time"].values).all()
    assert (tb[:, 0] == ds["time"].values - np.timedelta64(1, "h")).all()       # interval ending at t
    assert np.allclose(raw["lat_bnds"].values[0], [-33.75, -33.65])
    assert raw["lon"].attrs["bounds"] == "lon_bnds"
    assert "height_2m" in raw["tas"].attrs["coordinates"] and "height_10m" in raw["uas"].attrs["coordinates"]
    assert float(raw["height_10m"]) == 10.0 and raw["height_2m"].attrs["standard_name"] == "height"
    assert "height" not in raw["pr"].attrs.get("coordinates", "")
    back = io.open_intermediate(p)
    assert set(back.variables) == set(ds.variables)
    for v in ds.data_vars:
        xr.testing.assert_allclose(back[v], ds[v].astype("float32"), rtol=1e-6)
        assert back[v].attrs == ds[v].attrs
    assert back.attrs == ds.attrs


def test_heights_only_when_the_product_states_them(tmp_path):
    p = io.write_intermediate(_with_period(source(times=24)), tmp_path / "g.nc", Provenance(product="s"))
    raw = xr.open_dataset(p, decode_coords=False)
    assert "height_2m" not in raw.variables and "coordinates" not in raw["tas"].attrs


def test_three_hourly_bounds_from_the_resolution(tmp_path):
    ds = _with_period(source(times=8).resample(time="3h", label="right", closed="right").mean(), "PT3H")
    ds = ds.isel(time=slice(1, None))
    tb = schema.cf_encode(ds)["time_bnds"].values
    assert (tb[:, 1] - tb[:, 0] == np.timedelta64(3, "h")).all()


def test_projected_grid_has_crs_and_tilted_surface_comment(north_plane_dem, tmp_path):
    src = source(orog=3500.0, times=24).assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    out, prov = downscale(_with_period(schema.finalize(src, "synthetic")), tg,
                          ScalingOptions(ratio_min=1.0, rlds_parameterization="crawford_duchon"))
    p = io.write_intermediate(out, tmp_path / "s.nc", prov)
    raw = xr.open_dataset(p, decode_coords=False)
    assert raw["crs"].attrs["grid_mapping_name"] == "transverse_mercator"
    assert "32719" in raw["crs"].attrs["crs_wkt"] or "UTM zone 19S" in raw["crs"].attrs["crs_wkt"]
    assert raw["tas"].attrs["grid_mapping"] == "crs" and raw["orog"].attrs["grid_mapping"] == "crs"
    assert raw["x"].attrs["standard_name"] == "projection_x_coordinate"
    assert "lat" in raw["tas"].attrs["coordinates"]
    assert "sloped" in raw["rsds"].attrs["comment"]
    assert "comment" not in raw["tas"].attrs
    back = io.open_intermediate(p)
    assert "crs" not in back.variables and "comment" not in back["rsds"].attrs
    assert "grid_mapping" not in back["tas"].attrs
    assert schema.validate(back).ok


def test_points_file_names_as_characters(tmp_path):
    src = _with_period(source(times=24)).assign_attrs({schema.HEIGHTS_ATTR: "2 10"})
    tg = Target.from_points([-33.57, -33.62], [-70.05, -70.12], [3800.0, 3100.0], names=["Yeso", "Toro"])
    out, prov = downscale(src, tg, ScalingOptions(rlds_parameterization="crawford_duchon"))
    p = io.write_intermediate(out, tmp_path / "p.nc", prov)
    raw = xr.open_dataset(p, decode_coords=False)
    assert "point" not in raw.variables
    assert "name_strlen" in xr.open_dataset(p, decode_coords=False, decode_cf=False).dims   # char array, not vlen
    back = io.open_intermediate(p)
    assert list(back["point"].values) == ["Yeso", "Toro"]
    xr.testing.assert_allclose(back["tas"], out["tas"].astype("float32"), rtol=1e-6)


@pytest.mark.skipif(not os.environ.get("FORKAIROS_CFCHECKS"),
                    reason="set FORKAIROS_CFCHECKS to a cfchecks executable (an isolated environment)")
def test_written_files_pass_the_cf_checker(north_plane_dem, tmp_path):
    src = _with_period(source(times=24)).assign_attrs({schema.HEIGHTS_ATTR: "2 10"})
    files = [io.write_intermediate(src, tmp_path / "g.nc", Provenance(product="s"))]
    src = src.assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    out, prov = downscale(src, tg, ScalingOptions(ratio_min=1.0, rlds_parameterization="crawford_duchon"))
    files.append(io.write_intermediate(out, tmp_path / "s.nc", prov))
    for f in files:
        r = subprocess.run([os.environ["FORKAIROS_CFCHECKS"], "-v", "1.8", str(f)], capture_output=True, text=True)
        assert "ERRORS detected: 0" in r.stdout and "WARNINGS given: 0" in r.stdout, r.stdout
