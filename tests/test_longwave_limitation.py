"""Known limitation of the TopoSCALE-style longwave (elevation_emissivity) at high, dry sites,
and the explicit ways to avoid it.

Case: Rio Toro, 12-sep-2026 16:00 UTC, a target cell at ~5000 m. Values are ERA5 (ARCO copy)
interpolated to that cell; contains modified Copernicus Climate Change Service information 2026.
ERA5 gives an all-sky emissivity (0.44) below the clear-sky one of the empirical formulas
(0.64 Konzelmann), so the "cloud part" carried to the target is negative; the pressure levels
give almost no humidity at 550 hPa (0.1 %), so the clear-sky emissivity at the target drops
too. TopoPyScale (toposcale_core.longwave, commit f3076fd45f) uses the same scheme without
clipping. See the manual, chapter 13.
"""
import numpy as np
import pytest
import xarray as xr

from forkairos import schema
from forkairos.scaling import ScalingOptions, Target, downscale, methods, plan

from test_scaling import north_plane_dem, source  # noqa: F401  (fixture)

D = xr.DataArray
CASE = dict(rlds_s=119.5, tas_s=262.6, hurs_s=27.7, tas_t=262.1, hurs_t=0.02, svf=0.999)


@pytest.mark.parametrize("constants", ["konzelmann", "gubler"])
def test_case_gives_an_implausible_emissivity_with_either_formula(constants):
    c = CASE
    info = {}
    r = methods.longwave_elevation(D(c["rlds_s"]), D(c["tas_s"]), D(c["hurs_s"]), D(c["tas_t"]), D(c["hurs_t"]),
                                   c["svf"], constants, info)
    assert info["negative_cloud_term_fraction"] == 1.0
    assert info["effective_emissivity_min"] < 0.2         # the limitation: not a bug of one constant set
    assert float(r) < 60.0


def _dry_source():
    ds = source(times=24, orog=3000.0)
    ds["rlds"] = ds["rlds"] * 0 + 150.0                    # all-sky emissivity ~0.6 at 268 K: below clear sky
    ds["hurs"] = ds["hurs"] * 0 + 5.0
    return schema.finalize(ds, "synthetic")


def test_negative_cloud_term_is_recorded_and_noted():
    tg = Target.from_points([-33.6], [-70.1], [4500.0])
    out, prov = downscale(_dry_source(), tg, ScalingOptions(rlds_method="auto"))
    d = {x.variable: x for x in prov.scaling}["rlds"]
    assert d.method == "elevation_emissivity"
    assert d.parameters["negative_cloud_term_fraction"] == 1.0
    assert 0 < d.parameters["effective_emissivity_min"] < 1
    assert any("cloud part' carried to the target is negative" in n for n in prov.notes)


@pytest.mark.parametrize("method, expected", [("interpolation", "interpolation"), ("sky_view", "interpolation")])
def test_altitude_correction_of_longwave_can_be_switched_off(method, expected):
    tg = Target.from_points([-33.6], [-70.1], [4500.0])                       # points: no terrain
    src = _dry_source()
    out, prov = downscale(src, tg, ScalingOptions(rlds_method=method))
    d = {x.variable: x for x in prov.scaling}["rlds"]
    assert d.method == expected and f"rlds_method='{method}'" in d.reason
    np.testing.assert_allclose(out["rlds"].values, 150.0)                     # the product's, unchanged
    assert not any("cloud part" in n for n in prov.notes)


def test_sky_view_only_on_terrain(north_plane_dem):
    src = _dry_source().assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
    tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    d = {x.variable: x for x in plan(src, tg, ScalingOptions(rlds_method="sky_view"))[0]}["rlds"]
    assert d.method == "terrain" and "no altitude correction" in d.reason
    assert schema.history_categories(downscale(src, tg, ScalingOptions(rlds_method="sky_view"))[0]["rlds"]) \
        >= {"terrain_radiation"}


def test_invalid_scaled_result_is_not_silent():
    tg = Target.from_points([-33.6], [-70.1], [4500.0])
    src = _dry_source()
    src["rlds"] = src["rlds"] * 0 + 60.0                   # pushes the scaled value under the accepted range
    out, prov = downscale(src, tg, ScalingOptions(rlds_method="auto"))
    assert float(out["rlds"].min()) < 50
    assert any("does not pass validation" in n and "rlds" in n for n in prov.notes)


def test_default_is_interpolation_and_the_correction_is_optional():
    """Since the review of 29-dic-2026 (after the v0.2.0rc1 tag) the product longwave is only interpolated unless asked."""
    tg = Target.from_points([-33.6], [-70.1], [4500.0])
    assert ScalingOptions().rlds_method == "interpolation"
    out, prov = downscale(_dry_source(), tg, ScalingOptions())
    d = {x.variable: x for x in prov.scaling}["rlds"]
    assert d.method == "interpolation" and "the default" in d.reason
    assert prov.config["scaling_options"]["rlds_method"] == "interpolation"      # recorded
    np.testing.assert_allclose(out["rlds"].values, 150.0)
    assert {x.variable: x for x in plan(_dry_source(), tg, ScalingOptions(rlds_method="auto"))[0]}[
        "rlds"].method == "elevation_emissivity"                                  # still available


def test_unknown_rlds_method():
    with pytest.raises(ValueError, match="rlds_method"):
        plan(_dry_source(), Target.from_points([-33.6], [-70.1], [4500.0]), ScalingOptions(rlds_method="x"))
