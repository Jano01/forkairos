"""DEM download, with synthetic tiles (no network) and one optional real download."""
import json

import numpy as np
import pytest
import rasterio
from rasterio.io import MemoryFile
from rasterio.transform import from_origin

from forkairos import Domain, dem

DOMAIN = Domain.from_bbox((-70.30, -33.80, -69.90, -33.50), name="yeso")   # crosses W071/W070


def plane(lon, lat):
    return 3000.0 + 2000.0 * (lon + 70.0) - 1500.0 * (lat + 33.5)


class FakeTiles:
    """Planar heights in 1-degree tiles; ``absent`` tiles do not exist (sea)."""

    def __init__(self, absent=(), void=None):
        self.absent, self.void, self.calls = set(absent), void, []

    def __call__(self, product, lat, lon):
        self.calls.append((lat, lon))
        if (lat, lon) in self.absent:
            return None
        n = 3600 // product.arcsec
        step = 1.0 / n
        lons = lon + (np.arange(n) + 0.5) * step
        lats = lat + 1 - (np.arange(n) + 0.5) * step
        z = plane(lons[None, :], lats[:, None]).astype("float32")
        if self.void is not None:
            z[self.void] = np.nan
        mem = MemoryFile()
        with mem.open(driver="GTiff", width=n, height=n, count=1, dtype="float32", crs="EPSG:4326",
                      transform=from_origin(lon, lat + 1, step, step), nodata=np.nan) as f:
            f.write(z, 1)
        return mem.open()


def test_tile_names():
    assert dem.PRODUCTS["cop30"].url(-34, -71).endswith(
        "copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_S34_00_W071_00_DEM/"
        "Copernicus_DSM_COG_10_S34_00_W071_00_DEM.tif")
    assert "copernicus-dem-90m" in dem.PRODUCTS["cop90"].url(-34, -71)
    assert "COG_30_S34_00_W071" in dem.PRODUCTS["cop90"].url(-34, -71)
    assert dem.PRODUCTS["nasadem"].url(-36, -71).endswith("NASADEM_HGT_s36w071.tif")
    assert dem.PRODUCTS["alos"].url(-36, -71).endswith("ALPSMLC30_S036W071_DSM.tif")
    assert dem.PRODUCTS["cop30"].url(5, 6).endswith("Copernicus_DSM_COG_10_N05_00_E006_00_DEM.tif")


def test_tiles_for():
    assert dem.tiles_for((-70.3, -33.8, -69.9, -33.5)) == [(-34, -71), (-34, -70)]
    assert dem.tiles_for((-71.0, -36.0, -70.0, -35.0)) == [(-36, -71)]
    assert len(dem.tiles_for((-72.2, -35.3, -70.3, -34.6))) == 6


@pytest.mark.parametrize("product", ["cop90", "nasadem"])
def test_fetch_reprojects_and_records(tmp_path, product):
    tiles = FakeTiles()
    r = dem.fetch(DOMAIN, product, out=tmp_path / "dem.tif", resolution=200, margin_m=1000,
                  open_tile=tiles)
    assert r.crs == "EPSG:32719" and r.resolution == 200 and r.empty_cells == 0
    assert set(tiles.calls) == {(-34, -71), (-34, -70)}
    with rasterio.open(r.path) as f:
        z = f.read(1).astype(float)
        assert f.crs.to_string() == "EPSG:32719" and f.res == (200.0, 200.0)
        assert f.tags()["vertical_datum"] in ("EGM2008", "EGM96")
        rows, cols = np.mgrid[0:f.height, 0:f.width]
        xs, ys = rasterio.transform.xy(f.transform, rows.ravel(), cols.ravel())
    from pyproj import Transformer
    lon, lat = Transformer.from_crs("EPSG:32719", "EPSG:4326", always_xy=True).transform(xs, ys)
    err = np.abs(z.ravel() - plane(np.array(lon), np.array(lat)))
    assert np.nanmax(err) < 5.0                     # a plane survives reprojection and averaging
    # the domain box (bounds) lies inside the file extent, with the margin
    (bx0, by0, bx1, by1), (ex0, ey0, ex1, ey1) = r.bounds, r.extent
    assert ex0 == bx0 - 1000 and ey1 == by1 + 1000
    rec = json.loads((tmp_path / "dem.tif.json").read_text(encoding="utf-8"))
    assert rec["product"] == f"dem:{product}" and rec["config"]["resampling"] == "average"
    assert dem.PRODUCTS[product].doi in rec["notes"][0]
    assert "sig=" not in json.dumps(rec)            # no SAS token in the record


def test_missing_tile_is_an_error_unless_confirmed_as_sea(tmp_path):
    void = (slice(0, 1200), slice(0, 1200))         # the whole W071 tile empty
    with pytest.raises(ValueError, match="do not exist at the provider.*missing_tiles='sea'"):
        dem.fetch(DOMAIN, "cop90", out=tmp_path / "x.tif", resolution=500, margin_m=0,
                  open_tile=FakeTiles(absent={(-34, -70)}))
    assert not (tmp_path / "x.tif").exists()
    r = dem.fetch(DOMAIN, "cop90", out=tmp_path / "a.tif", resolution=500, margin_m=0,
                  open_tile=FakeTiles(absent={(-34, -70)}), missing_tiles="sea")
    with rasterio.open(r.path) as f:
        z = f.read(1)
    assert r.missing_tiles == [(-34, -70)] and r.empty_cells == 0
    assert (z == 0).any() and (z > 1000).any()
    assert any("taken as sea because the caller said so" in n for n in r.provenance.notes)
    r2 = dem.fetch(DOMAIN, "cop90", out=tmp_path / "b.tif", resolution=500, margin_m=0,
                   open_tile=FakeTiles(void=void))
    assert r2.empty_cells > 0 and any("voids" in n for n in r2.provenance.notes)


def test_target_from_result(tmp_path):
    r = dem.fetch(DOMAIN, "cop90", out=tmp_path / "dem.tif", resolution=100, margin_m=1000,
                  open_tile=FakeTiles())
    t = r.target(resolution=500, n_azimuth=4)
    assert t.kind == "grid" and t.spacing_m == 500 and t.has_terrain
    assert not np.isnan(t.ds["elevation"]).any()


def test_errors(tmp_path):
    with pytest.raises(ValueError, match="Unknown DEM product"):
        dem.fetch(DOMAIN, "srtm", open_tile=FakeTiles())
    with pytest.raises(ValueError, match="projected"):
        dem.fetch(DOMAIN, "cop90", crs="EPSG:4326", open_tile=FakeTiles())


def test_tokens_cached():
    calls = []
    tok = dem._Tokens(fetch_json=lambda url: calls.append(url) or {"token": "sv=x&sig=y"})
    assert tok("nasadem") == tok("nasadem") == "sv=x&sig=y"
    assert calls == [dem.PC_TOKEN_API.format(collection="nasadem")]


@pytest.mark.network
def test_real_cop90(tmp_path):
    small = Domain.from_bbox((-70.10, -33.70, -70.05, -33.65))
    r = dem.fetch(small, "cop90", out=tmp_path / "dem.tif", margin_m=0)
    with rasterio.open(r.path) as f:
        z = f.read(1)
    assert 2000 < np.nanmean(z) < 5000 and r.empty_cells == 0
