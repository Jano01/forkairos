"""Regrid of a projected source (WRF-SAAG Lambert grid) to a regular lat-lon grid.

The source is built here on the real WRF-SAAG grid around El Yeso (rows 680..699, columns
455..474, 4 km); the checks are quantitative: precipitation mass, the weights against an
independent overlap with finer edges, fields that the method must reproduce exactly
(constants; linear fields in x/y for the bilinear part), stamps, provenance, CHM."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from pyproj import Transformer
from shapely.geometry import Polygon, box

from forkairos import provenance, regrid, schema
from forkairos.adapters import wrf_saag as W
from forkairos.provenance import Provenance
from forkairos.writers import chm

GRID = regrid.GRIDS["cr2met"]


def lambert_source(nt=6, rows=(680, 700), cols=(455, 475), seed=0):
    j, i = np.arange(*rows), np.arange(*cols)
    y, _ = W.grid_xy(j, np.full_like(j, i[0]))
    _, x = W.grid_xy(np.full_like(i, j[0]), i)
    X, Y = np.meshgrid(x, y)
    lon, lat = Transformer.from_crs(W.crs_proj4(), "EPSG:4326", always_xy=True).transform(X, Y)
    t = pd.date_range("2020-07-04 01:00", periods=nt, freq="h")
    rng = np.random.default_rng(seed)
    sh = (nt, j.size, i.size)
    lin = 270.0 + 1e-4 * (X - X.mean()) - 2e-4 * (Y - Y.mean())          # linear in x/y
    ds = xr.Dataset({
        "tas": (("time", "y", "x"), np.broadcast_to(lin, sh) + np.arange(nt)[:, None, None]),
        "hurs": (("time", "y", "x"), rng.uniform(40, 90, sh)),
        "pr": (("time", "y", "x"), rng.gamma(0.7, 3e-4, sh)),
        "rsds": (("time", "y", "x"), rng.uniform(0, 600, sh)),
        "rlds": (("time", "y", "x"), rng.uniform(200, 320, sh)),
        "uas": (("time", "y", "x"), rng.normal(2, 1, sh)),
        "vas": (("time", "y", "x"), rng.normal(-1, 1, sh)),
        "ps": (("time", "y", "x"), np.full(sh, 70000.0)),
        "orog": (("y", "x"), 2500.0 + 0.01 * (X - X.min())),
    }, coords={"time": t, "y": y, "x": x, "lat": (("y", "x"), lat), "lon": (("y", "x"), lon)})
    ds.attrs.update(time_coverage_start="2020-07-04T00:00:00", time_coverage_end=str(t[-1].isoformat()),
                    time_coverage_resolution="PT1H")
    from forkairos.adapters.base import complete_derived
    return schema.finalize(complete_derived(ds), product="synthetic WRF-SAAG", crs=W.crs_proj4())


def test_targets_are_whole_cells_inside_the_source():
    ds = lambert_source()
    g = regrid.projected_geometry(ds, GRID)
    assert len(g["lat"]) >= 10 and len(g["lon"]) >= 10
    assert np.allclose((g["lat"] * 20) % 1, 0.5) and np.allclose((g["lon"] * 20) % 1, 0.5)
    assert np.allclose(g["weights"].sum(1), 1.0)
    # every target cell is covered: the overlaps add up to its whole area
    assert np.allclose(g["overlap_m2"].sum(1), g["target_area_m2"], rtol=1e-12)
    # a 0.05 degree cell is ~4.6 x 5.6 km here: 4 to 6 source cells of 4 km take part
    n = (g["weights"] > 0).sum(1)
    assert n.min() >= 2 and n.max() <= 9


def test_precipitation_mass_is_conserved():
    ds = lambert_source()
    out = regrid.regrid(ds, GRID)
    g = regrid.projected_geometry(ds, GRID)
    T = ds.sizes["time"]
    target = (out["pr"].values.reshape(T, -1) * g["target_area_m2"]).sum(1)
    source = (ds["pr"].transpose("time", "y", "x").values.reshape(T, -1) * g["overlap_m2"].sum(0)).sum(1)
    assert np.allclose(target, source, rtol=1e-12)
    # a constant field stays constant; the mean never leaves the range of the cells it covers
    c = regrid.regrid(ds.assign(pr=ds["pr"] * 0 + 1e-3), GRID)
    assert np.allclose(c["pr"], 1e-3, rtol=1e-12)
    assert float(out["pr"].min()) >= float(ds["pr"].min()) and float(out["pr"].max()) <= float(ds["pr"].max())


def test_weights_match_an_independent_overlap():
    ds = lambert_source(nt=1)
    g = regrid.projected_geometry(ds, GRID)
    to_src = Transformer.from_crs("EPSG:4326", ds.attrs["crs"], always_xy=True)
    X, Y = np.meshgrid(ds["x"].values, ds["y"].values)
    for k in (0, len(g["target_area_m2"]) // 2, len(g["target_area_m2"]) - 1):
        la, lo = g["lat"][k // len(g["lon"])], g["lon"][k % len(g["lon"])]
        px, py = to_src.transform(*regrid._cell_ring(lo, la, GRID.spacing / 2, 128))
        P = Polygon(zip(px, py))
        w = np.array([box(a - 2000, b - 2000, a + 2000, b + 2000).intersection(P).area
                      for a, b in zip(X.ravel(), Y.ravel())])
        assert np.abs(w / w.sum() - g["weights"][k]).max() < 1e-4


def test_bilinear_reproduces_linear_fields_and_keeps_stamps():
    ds = lambert_source()
    out = regrid.regrid(ds, GRID)
    to_src = Transformer.from_crs("EPSG:4326", ds.attrs["crs"], always_xy=True)
    LO, LA = np.meshgrid(out["lon"].values, out["lat"].values)
    tx, ty = to_src.transform(LO, LA)
    X0, Y0 = np.meshgrid(ds["x"].values, ds["y"].values)
    expect = 270.0 + 1e-4 * (tx - X0.mean()) - 2e-4 * (ty - Y0.mean())
    inner = (tx >= ds.x.min().item()) & (tx <= ds.x.max().item()) & (ty >= ds.y.min().item()) & (ty <= ds.y.max().item())
    assert np.allclose(out["tas"].isel(time=0).values[inner], expect[inner], atol=1e-9)
    assert (out["time"].values == ds["time"].values).all()
    for a in schema.COVERAGE_ATTRS:
        assert out.attrs[a] == ds.attrs[a]
    assert "crs" not in out.attrs and out.attrs["regridded_from_crs"] == W.crs_proj4()
    assert "conservative (exact polygon overlap" in out["pr"].attrs[schema.HISTORY_ATTR]
    assert "bilinear in the source x/y" in out["tas"].attrs[schema.HISTORY_ATTR]
    assert "recomputed" in out["sfcWindDir"].attrs[schema.HISTORY_ATTR]
    assert schema.validate(out).errors == []
    assert int(sum(out[v].isnull().sum() for v in out.data_vars)) == 0


def test_wind_direction_and_dewpoint_recomputed():
    ds = lambert_source()
    out = regrid.regrid(ds, GRID)
    from forkairos.units import wind_direction
    assert np.allclose(out["sfcWindDir"], wind_direction(out["uas"], out["vas"], out.get("sfcWind")), equal_nan=True)
    spd = np.hypot(out["uas"], out["vas"])
    assert (out["sfcWind"] >= spd - 1e-9).all()


def test_refusals():
    ds = lambert_source()
    with pytest.raises(ValueError, match="No 0.5 degree"):
        regrid.regrid(ds, regrid.LatLonGrid(0.5))
    bad = ds.copy()
    bad["pr"] = bad["pr"].where(bad["pr"] > 1e-3)
    with pytest.raises(ValueError, match="missing values"):
        regrid.regrid(bad, GRID)
    irregular = ds.assign_coords(x=ds["x"].values + np.r_[0, np.zeros(ds.sizes["x"] - 2), 100.0])
    with pytest.raises(ValueError, match="not regular"):
        regrid.regrid(irregular, GRID)
    with pytest.raises(ValueError, match="lat, lon"):
        regrid.regrid(ds.drop_attrs() if hasattr(ds, "drop_attrs") else ds.assign_attrs(crs=""), GRID)


def test_native_grid_untouched_and_chm_file(tmp_path):
    ds = lambert_source()
    before = ds.copy(deep=True)
    out = regrid.regrid(ds, GRID)
    assert ds.identical(before)                                  # the native dataset is kept as it was
    with pytest.raises(ValueError, match="lat-lon"):
        chm.write(ds, tmp_path / "native.nc", Provenance(product="x"))
    p = chm.write(out, tmp_path / "chm.nc", Provenance(product="x"), lapse_rate=0.0065)
    c = xr.open_dataset(p)
    assert {"t", "rh", "p", "Qsi", "vw_dir"} <= set(c.data_vars) and c.sizes["time"] == ds.sizes["time"]
    assert provenance.check(p, full=True) == []
