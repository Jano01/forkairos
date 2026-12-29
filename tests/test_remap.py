"""Mass-conserving remapping of precipitation (scaling.remap)."""
import numpy as np
import pytest
import xarray as xr
from scipy import sparse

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


# ----------------------------------------------------------------- conservation, step by step
def _toy(areas, src, bil, target_area=None):
    A = sparse.csr_matrix(np.asarray(areas, dtype=float))
    nt_cells, ns = A.shape
    ov = remap.Overlap(A, np.ones(nt_cells) if target_area is None else np.asarray(target_area, float),
                       (1, ns), (1, nt_cells))
    P = xr.DataArray(np.asarray(src, float)[:, None, :], dims=("time", "lat", "lon"))
    B = xr.DataArray(np.asarray(bil, float)[:, None, :], dims=("time", "y", "x"))
    return ov, P, B


def test_fallback_keeps_the_mass_of_shared_cells():
    """Regression: a target cell shared by a source cell with zero bilinear mean and a
    sane neighbour used to take the whole conservative value on top of the neighbour's
    share (13.5 became 16.5)."""
    ov, P, B = _toy([[1, 0], [.5, .5], [0, 1]], [[3, 6]], [[0, 0, 4]])
    out, frac = remap.bilinear_conserving(P, B, ov)
    assert remap.mass(out, ov) == pytest.approx(remap.source_mass(P, ov))
    assert remap.source_mass(P, ov)[0] == pytest.approx(13.5)
    assert frac == pytest.approx(2 / 3)                       # t0 and t1 receive a constant part
    assert out.ravel() == pytest.approx([3.0, 1.5, 9.0])   # t1: half of t0's constant, zero bilinear


@pytest.mark.parametrize("case", ["partial", "zero", "fallback", "boundary"])
def test_mass_is_conserved_at_every_time_step(case):
    rng = np.random.default_rng(1)
    nt = 5
    areas = [[1, 0, 0], [.4, .6, 0], [0, 1, 0], [0, .3, .7], [0, 0, .5]]   # last target cell half outside
    src = rng.uniform(0, 5, (nt, 3))
    bil = rng.uniform(0, 5, (nt, 5))
    if case == "zero":
        src[2] = 0.0
        bil[2] = 0.0
    if case == "fallback":
        bil[:, :2] = 0.0                                          # bilinear mean of cell 0 is zero
    if case == "boundary":
        bil[1, 1] = 0.0
        src[1, 0] = 0.0
    ov, P, B = _toy(areas, src, bil)
    out, _ = remap.bilinear_conserving(P, B, ov)
    assert np.allclose(remap.mass(out, ov), remap.source_mass(P, ov), rtol=1e-12)
    assert np.isfinite(out).all() and (out >= 0).all()


@pytest.mark.parametrize("step_h", [1, 3])
def test_conserving_remaps_keep_mass_per_step_on_a_grid(grid, step_h):
    ds = src_field(times=8)
    ds = ds.assign_coords(time=ds["time"].values[0] + np.arange(8) * np.timedelta64(step_h, "h"))
    ds["pr"][2] = 0.0                                              # a dry step
    ds["pr"][3, 0, 0] = 1e-4                                       # one wet cell among dry ones
    ds["pr"][3, 1:, :] = 0.0
    ov = remap.overlap(ds, grid)
    bil = _to_target(ds["pr"], grid)
    for out in (remap.conservative(ds["pr"], ov), remap.bilinear_conserving(ds["pr"], bil, ov)[0]):
        assert np.allclose(remap.mass(out, ov), remap.source_mass(ds["pr"], ov), rtol=1e-10, atol=1e-30)
