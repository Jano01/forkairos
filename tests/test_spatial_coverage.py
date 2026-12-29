"""F06: the product and the DEM must cover the target; nothing is filled silently."""
import numpy as np
import pytest

from forkairos.scaling import ScalingOptions, Target, downscale, plan

from test_scaling import source, write_dem

# source() cells: centres lat -33.70..-33.50, lon -70.20..-70.00 every 0.1 deg (edges +-0.05)


def test_target_far_outside_the_product_fails():
    far = Target.from_points([-35.0], [-72.0], [3000.0])
    with pytest.raises(ValueError, match="outside the product cells"):
        downscale(source(), far, ScalingOptions())


def test_edge_between_outer_centre_and_cell_edge_uses_nearest():
    edge = Target.from_points([-33.47], [-70.10], [3000.0])        # 0.03 deg past the last centre
    _, diag = plan(source(), edge)
    assert diag["target_edge_nearest_fraction"] == 1.0
    out, prov = downscale(source(), edge, ScalingOptions())
    assert not out["tas"].isnull().any()
    assert any("nearest cell used" in n for n in prov.notes)
    beyond = Target.from_points([-33.44], [-70.10], [3000.0])      # past the cell edge (-33.45)
    with pytest.raises(ValueError, match="outside the product cells"):
        plan(source(), beyond)


def test_missing_product_values_are_not_filled():
    src = source()
    src["tas"][:, 1, 1] = np.nan
    inside = Target.from_points([-33.62], [-70.08], [3000.0])
    with pytest.raises(ValueError, match="Missing values in the product for tas"):
        downscale(src, inside, ScalingOptions())


def test_product_subset_too_small_for_bilinear_fails():
    one_row = source().isel(lat=[1])
    with pytest.raises(ValueError, match="at least 2 x 2"):
        plan(one_row, Target.from_points([-33.60], [-70.10], [3000.0]))


def test_dem_missing_part_of_the_horizon_margin_is_reported(tmp_path):
    rows = np.arange(30)[:, None]
    dem = write_dem(tmp_path / "small.tif", 3000.0 + 20.0 * rows + 0 * np.arange(30)[None, :],
                    x0=400000.0, y0=6290000.0, res=100.0)              # 3 x 3 km, no room for a 1 km margin
    tg = Target.from_dem(str(dem), (400000, 6287000, 403000, 6290000), 200, horizon_buffer_m=1000)
    assert tg.ds.attrs["horizon_margin_covered_fraction"] < 1.0
    assert not np.isnan(tg.ds["slope"]).any()                        # edge slopes still defined
    np.testing.assert_allclose(np.tan(tg.ds["slope"].values), 0.2, rtol=1e-6)
    src = source().assign_coords(lat=[-33.62, -33.58, -33.54], lon=[-70.10, -70.06, -70.02])
    _, prov = downscale(src, tg, ScalingOptions())
    assert any(n.startswith("WARNING: the DEM covers only") for n in prov.notes)
