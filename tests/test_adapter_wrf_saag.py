"""WRF-SAAG adapter, offline: a small archive in the GDEX layout is built here.

The files are NetCDF-4 with shuffle + zlib in chunks, as on GDEX; their grid is the first
12 x 12 cells of the real WRF-SAAG grid (latitude/longitude from the projection), so the
placement of a domain, the Lambert coordinates, the radiation buckets (a small BUCKET_J that
rolls over during the day) and the wind rotation (a known angle) are checked against values
written here. The byte-range reader is checked on the same files with the network replaced
by reads of the local file.
"""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import Domain, io, provenance, schema
from forkairos.adapters import wrf_saag as W

pytest.importorskip("h5py")

N = 12                       # cells of the synthetic grid (rows and columns 0..11 of the real one)
DAY = "2010-01-01"
ALPHA = np.radians(30.0)
BUCKET = 1.0e7               # J m-2 (the real files use 1e9): rolls over every ~9 h at 300 W m-2
GLOBAL = {"TRUELAT1": -5.0, "TRUELAT2": -40.0, "STAND_LON": -58.0, "CEN_LAT": -22.000015258789062,
          "CEN_LON": -58.0, "DX": 4000.0, "DY": 4000.0, "MAP_PROJ": 1, "CU_PHYSICS": 0,
          "PREC_ACC_DT": 60.0, "BUCKET_MM": 100.0, "BUCKET_J": BUCKET, "TITLE": "synthetic WRF-SAAG"}


def latlon():
    from pyproj import Transformer
    j, i = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    y, x = W.grid_xy(j, i)
    lon, lat = Transformer.from_crs(W.crs_proj4(), "EPSG:4326", always_xy=True).transform(x, y)
    return lat, lon


def write_nc(path, fields, attrs=None, three_d=True):
    import netCDF4
    path.parent.mkdir(parents=True, exist_ok=True)
    with netCDF4.Dataset(path, "w") as nc:
        nc.createDimension("Time", 1)
        nc.createDimension("south_north", N)
        nc.createDimension("west_east", N)
        for k, v in {**GLOBAL, **(attrs or {})}.items():
            nc.setncattr(k, v)
        dims = ("Time", "south_north", "west_east") if three_d else ("south_north", "west_east")
        for name, a in fields.items():
            a = np.asarray(a)
            var = nc.createVariable(name, a.dtype, dims, zlib=True, shuffle=True,
                                    chunksizes=(1, 5, 7) if three_d else (5, 7))
            var[:] = a[None] if three_d else a


def total_j(rate, k):
    return rate * 3600.0 * k                         # J m-2 accumulated since 00:00 of DAY


@pytest.fixture
def archive(tmp_path):
    root = tmp_path / "gdex"
    lat, lon = latlon()
    hgt = 1000.0 + 10.0 * np.arange(N * N, dtype="float32").reshape(N, N)
    write_nc(root / W.CONSTANTS, {"XLAT": lat.astype("float32"), "XLONG": lon.astype("float32"), "HGT": hgt,
                                  "COSALPHA": np.full((N, N), np.cos(ALPHA), "float32"),
                                  "SINALPHA": np.full((N, N), np.sin(ALPHA), "float32"),
                                  "LANDMASK": np.ones((N, N), "float32")}, three_d=False)
    for k, t in enumerate(pd.date_range(DAY, periods=25, freq="h")):
        sw, lw = total_j(300.0, k), total_j(250.0, k)
        f = {"T2": np.full((N, N), 270.0 + k, "float32"), "Q2": np.full((N, N), 0.002, "float32"),
             "PSFC": np.full((N, N), 80000.0, "float32"), "U10": np.full((N, N), 2.0, "float32"),
             "V10": np.zeros((N, N), "float32"), "PREC_ACC_NC": np.full((N, N), 3.6, "float32"),
             "SNOW_ACC_NC": np.full((N, N), 1.8, "float32"),
             "ACSWDNB": np.full((N, N), sw % BUCKET, "float32"), "I_ACSWDNB": np.full((N, N), sw // BUCKET, "int32"),
             "ACLWDNB": np.full((N, N), lw % BUCKET, "float32"), "I_ACLWDNB": np.full((N, N), lw // BUCKET, "int32")}
        write_nc(root / W.hourly_path(t), f)
    return root, lat, lon


def domain(lat, lon):
    """A box around cells 4..7 (rows and columns)."""
    la, lo = lat[4:8, 4:8], lon[4:8, 4:8]
    return Domain.from_bbox((float(lo.min()), float(la.min()), float(lo.max()), float(la.max())), name="t")


def test_grid_coordinates_match_the_projection(archive):
    _, lat, lon = archive
    from pyproj import Transformer
    x, y = Transformer.from_crs("EPSG:4326", W.crs_proj4(), always_xy=True).transform(lon, lat)
    j, i = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    gy, gx = W.grid_xy(j, i)
    assert np.abs(gx - x).max() < 1.0 and np.abs(gy - y).max() < 1.0
    assert np.allclose(np.diff(gx, axis=1), 4000.0) and np.allclose(np.diff(gy, axis=0), 4000.0)


def test_fetch_local_files(archive, tmp_path):
    root, lat, lon = archive
    f = W.fetch(domain(lat, lon), DAY, DAY, cache_dir=tmp_path / "cache", root=root)
    ds = f.ds
    assert schema.validate(ds).errors == []
    assert set(W.DEFAULT) <= set(ds.data_vars) and "orog" in ds
    assert ds.sizes["time"] == 24 and str(ds.time.values[0])[:16] == "2010-01-01T01:00"
    assert ds.sizes["y"] >= 4 and ds.sizes["x"] >= 4 and ds["lat"].ndim == 2
    assert ds.attrs["crs"] == W.crs_proj4()
    t = ds.tas.isel(y=0, x=0)
    assert float(t[0]) == 271.0 and float(t[-1]) == 294.0             # value of the stamp itself
    assert np.allclose(ds.pr, 3.6 / 3600) and np.allclose(ds.prsn, 1.8 / 3600)
    assert np.allclose(ds.rsds, 300.0, atol=1e-3) and np.allclose(ds.rlds, 250.0, atol=1e-3)   # across buckets
    assert np.allclose(ds.uas, 2 * np.cos(ALPHA)) and np.allclose(ds.vas, 2 * np.sin(ALPHA))
    q = 0.002 / 1.002
    assert np.allclose(ds.huss, q)
    assert 0 < float(ds.hurs.min()) and float(ds.hurs.max()) <= 105
    assert "liquid water" in ds.attrs["forkairos_hurs_basis"]
    j0, j1, i0, i1 = f.provenance.config["window_rows_cols"]
    assert np.allclose(ds.orog.values, 1000.0 + 10.0 * (np.arange(j0, j1)[:, None] * N + np.arange(i0, i1)))
    assert np.allclose(ds["lat"].values, lat[j0:j1, i0:i1], atol=1e-5)
    assert f.provenance.config["download"]["files"] == 26         # constants + 25 hours


def test_cache_provenance_and_intermediate_roundtrip(archive, tmp_path):
    root, lat, lon = archive
    dom = domain(lat, lon)
    first = W.fetch(dom, DAY, DAY, ["tas", "pr", "rsds"], tmp_path / "cache", root=root)

    class Gone(W.Source):
        def read(self, *a, **k):
            raise AssertionError("the cache should have been used")
    again = W.fetch(dom, DAY, DAY, ["tas", "pr", "rsds"], tmp_path / "cache", source=Gone())
    assert again.ds.identical(first.ds)
    p = io.write_intermediate(first.ds, tmp_path / "out.nc", first.provenance)
    assert provenance.check(p, full=True) == []
    back = io.open_intermediate(p).load()
    assert np.allclose(back.tas, first.ds.tas) and "crs" in xr.open_dataset(p, decode_coords=False).variables


def test_byte_range_reader_matches_h5py(archive, monkeypatch):
    """HttpSource on the local files: HDF5 layout from the real chunk index, chunks fetched as
    byte ranges and decoded (unshuffle + zlib), a window across chunk boundaries."""
    import fsspec
    import h5py
    root, _, _ = archive
    real = fsspec.filesystem
    monkeypatch.setattr(fsspec, "filesystem", lambda proto, **k: real("file"))

    class Local(W.HttpSource):
        def _range(self, url, start, size):
            with open(url, "rb") as fh:
                fh.seek(start)
                b = fh.read(size)
            self.bytes += len(b)
            return b

    src = Local(base_url=str(root))
    path = W.hourly_path(pd.Timestamp(DAY) + pd.Timedelta("5h"))
    window = (3, 11, 2, 9)                  # rows 3..10 across chunks of 5, columns 2..8 across 7
    got, attrs = src.read(path, ["T2", "I_ACSWDNB", "ACSWDNB"], window)
    with h5py.File(root / path) as h:
        for n in got:
            assert np.array_equal(got[n], h[n][0, 3:11, 2:9]) and got[n].dtype == h[n].dtype
    assert attrs["TRUELAT1"] == -5.0 and src.bytes > 0


def test_refusals(archive, tmp_path):
    root, lat, lon = archive
    dom = domain(lat, lon)
    with pytest.raises(ValueError, match="covers"):
        W.plan(dom, "2022-01-01", "2022-01-02", cache_dir=tmp_path, source=W.LocalSource(root))
    with pytest.raises(KeyError):
        W.plan(dom, DAY, DAY, ["tdps"], cache_dir=tmp_path, source=W.LocalSource(root))
    far = Domain.from_bbox((10.0, 10.0, 10.5, 10.5), name="far")
    with pytest.raises(ValueError, match="outside"):
        W.plan(far, DAY, DAY, cache_dir=tmp_path / "c1", source=W.LocalSource(root))
    corner = Domain.from_bbox((float(lon[0, 0]) - 0.01, float(lat[0, 0]) - 0.01,
                               float(lon[0, 0]) + 0.01, float(lat[0, 0]) + 0.01), name="corner")
    with pytest.raises(ValueError, match="edge"):
        W.plan(corner, DAY, DAY, cache_dir=tmp_path / "c2", source=W.LocalSource(root))
    with pytest.raises(FileNotFoundError):                 # an hour missing from the local archive
        (root / W.hourly_path(pd.Timestamp(DAY) + pd.Timedelta("7h"))).unlink()
        W.fetch(dom, DAY, DAY, ["tas"], tmp_path / "c3", root=root)


def test_refuses_another_grid_or_a_cumulus_scheme(archive, tmp_path):
    root, lat, lon = archive
    dom = domain(lat, lon)
    t = pd.Timestamp(DAY)
    write_nc(root / W.hourly_path(t + pd.Timedelta("3h")), {"T2": np.zeros((N, N), "float32")}, {"DX": 3000.0})
    with pytest.raises(ValueError, match="not the WRF-SAAG grid"):
        W.fetch(dom, DAY, DAY, ["tas"], tmp_path / "c1", root=root)
    for k in range(25):
        write_nc(root / W.hourly_path(t + pd.Timedelta(hours=k)),
                 {"PREC_ACC_NC": np.ones((N, N), "float32")}, {"CU_PHYSICS": 1})
    with pytest.raises(ValueError, match="CU_PHYSICS"):
        W.fetch(dom, DAY, DAY, ["pr"], tmp_path / "c2", root=root)


def test_projected_source_regrid_yes_scaling_no(archive, tmp_path):
    """Option A (regrid of a projected source) is in; option B (scaling) is not."""
    from forkairos import regrid
    from forkairos.scaling import coverage
    root, lat, lon = archive
    ds = W.fetch(domain(lat, lon), DAY, DAY, ["tas", "pr"], tmp_path / "c", root=root).ds
    out = regrid.regrid(ds, regrid.LatLonGrid(0.02))
    assert {"lat", "lon"} <= set(out.dims) and np.allclose(out.pr, 3.6 / 3600)

    class T:
        pass
    with pytest.raises(ValueError, match="projected"):
        coverage(ds, T())


def test_storage_estimate_and_availability():
    reqs_mb = W.MB_CHUNK
    assert all(v > 0 for v in reqs_mb.values())
    a = W.availability()
    assert a["first_stamp"].startswith("1999-12-31") and a["last_stamp"].startswith("2022-01-01")
    assert a["doi"] == "10.5065/6XQW-ZB02"
