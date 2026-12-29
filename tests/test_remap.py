"""Mass-conserving remapping of precipitation (scaling.remap)."""
import numpy as np
import pytest

from forkairos.scaling import ScalingOptions, Target, downscale, plan, remap
from forkairos.scaling import _to_target

from test_scaling import source, write_dem


@pytest.fixture
def grid(tmp_path):
    """30 x 30 km hillside at 500 m; the 12 km target spans 2 x 2 source cells of 0.1 deg."""
    rows = np.arange(60)[:, None]
    z = 3000.0 + 10.0 * rows + 0 * np.arange(60)[None, :]
    dem = write_dem(tmp_path / "dem.tif", z, x0=395000.0, y0=6295000.0, res=500.0)
    return Target.from_dem(str(dem), (400000, 6280000, 412000, 6292000), 500, horizon_buffer_m=1000)


def src_field(times=6):
    ds = source(times=times).assign_coords(lat=[-33.65, -33.55, -33.45], lon=[-70.1, -70.0, -69.9])
    rng = np.random.default_rng(0)
    ds["pr"] = ds["pr"].copy(data=rng.uniform(0, 3e-4, ds["pr"].shape))   # strong cell-to-cell contrast
    return ds


def test_overlap_covers_the_target(grid):
    ov = remap.overlap(src_field(), grid)
    assert ov.areas.shape == (24 * 24, 9)
    assert np.allclose(ov.covered, 1.0)
    assert (np.asarray(ov.areas.astype(bool).sum(axis=0)).ravel() > 0).sum() >= 4   # several source cells


def test_conservative_conserves_mass(grid):
    ds = src_field()
    ov = remap.overlap(ds, grid)
    out = remap.conservative(ds["pr"], ov)
    assert np.allclose(remap.mass(out, ov), remap.source_mass(ds["pr"], ov), rtol=1e-10)


def test_bilinear_conserving_conserves_the_total_mass(grid):
    """The integral over the target is kept; the mean of each source cell is not, in general:
    a target cell straddling two source cells mixes their factors."""
    ds = src_field()
    ov = remap.overlap(ds, grid)
    bil = _to_target(ds["pr"], grid)
    out, fallback = remap.bilinear_conserving(ds["pr"], bil, ov)
    assert fallback == 0.0
    assert np.allclose(remap.mass(out, ov), remap.source_mass(ds["pr"], ov), rtol=1e-10)
    # plain bilinear does not
    plain = remap.mass(bil.values, ov) / remap.source_mass(ds["pr"], ov)
    assert np.abs(plain - 1).max() > 1e-3
    # smoother than the piecewise-constant remap: fewer distinct values
    assert np.unique(out[0].round(12)).size > np.unique(remap.conservative(ds["pr"], ov)[0].round(12)).size


def test_uniform_field_is_unchanged(grid):
    ds = source(times=3).assign_coords(lat=[-33.65, -33.55, -33.45], lon=[-70.1, -70.0, -69.9])
    ov = remap.overlap(ds, grid)
    assert np.allclose(remap.conservative(ds["pr"], ov), 1e-4)
    out, _ = remap.bilinear_conserving(ds["pr"], _to_target(ds["pr"], grid), ov)
    assert np.allclose(out, 1e-4)


def test_plan_and_downscale(grid):
    ds = src_field(times=48)
    how = {d.variable: d for d in plan(ds, grid)[0]}
    assert how["pr"].parameters["remap"] == "bilinear"                 # default: smooth
    out, prov = downscale(ds, grid, ScalingOptions(precipitation_remap="bilinear_conserving"))
    ov = remap.overlap(ds, grid)
    assert np.allclose(remap.mass(out["pr"].values, ov), remap.source_mass(ds["pr"], ov), rtol=1e-6)
    d = {d.variable: d for d in prov.scaling}["pr"]
    assert d.parameters["fallback_fraction"] == 0.0
    assert d.parameters["target_cells_partly_outside_source"] == 0
    assert d.parameters["mass_ratio"] == pytest.approx(1.0, abs=1e-6)
    old, prov_old = downscale(ds, grid)
    assert not np.allclose(old["pr"].values, out["pr"].values)
    r = {d.variable: d for d in prov_old.scaling}["pr"].parameters["mass_ratio"]
    expected = remap.mass(old["pr"].values, ov).sum() / remap.source_mass(ds["pr"], ov).sum()
    assert r == pytest.approx(expected, abs=1e-6) and abs(r - 1) > 1e-4   # recorded, not hidden


def test_points_fall_back_to_bilinear():
    t = Target.from_points(lat=[-33.6], lon=[-70.1], elevation=[3500.0])
    how = {d.variable: d for d in plan(source(), t, ScalingOptions(precipitation_remap="conservative"))[0]}
    assert how["pr"].parameters["remap"] == "bilinear" and "points" in how["pr"].reason


def test_unknown_method_fails(grid):
    with pytest.raises(ValueError, match="precipitation_remap"):
        plan(src_field(), grid, ScalingOptions(precipitation_remap="nearest"))
