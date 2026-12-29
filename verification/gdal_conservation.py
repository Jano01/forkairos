"""Case gdal_conservation (verification/README.md): is GDAL's resampling conservative here?

    python verification/gdal_conservation.py > gdal_conservation.json

No network. A random precipitation-like field on 30 x 30 cells of the WRF-SAAG Lambert grid
around El Yeso is resampled to the CR2MET 0.05 degree grid with rasterio/GDAL
(``average``, ``sum``/area, ``bilinear``) and with forkairos.regrid, and each result is
compared, cell by cell, with the exact area-weighted mean of the source cells (the overlap of
polygons, recomputed here with 64 points per cell side). Only target cells entirely inside
the source are compared.
"""
import json

import numpy as np
import rasterio
import xarray as xr
from pyproj import Transformer
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject
from shapely.geometry import Polygon, box

from forkairos import regrid
from forkairos.adapters import wrf_saag as W

n, j0, i0 = 30, 670, 450
jj, ii = np.arange(j0, j0 + n), np.arange(i0, i0 + n)
y, _ = W.grid_xy(jj, np.full(n, i0))
_, x = W.grid_xy(np.full(n, j0), ii)
X, Y = np.meshgrid(x, y)
crs = W.crs_proj4()
lon2, lat2 = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform(X, Y)
a = np.random.default_rng(0).gamma(0.7, 2.0, (n, n))
ds = xr.Dataset({"pr": (("y", "x"), a)}, coords={"y": y, "x": x, "lat": (("y", "x"), lat2), "lon": (("y", "x"), lon2)},
                attrs={"crs": crs})
grid = regrid.GRIDS["cr2met"]
g = regrid.projected_geometry(ds, grid)
lat, lon = g["lat"], g["lon"]
to_xy = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
cells = [box(p - 2000, q - 2000, p + 2000, q + 2000) for p, q in zip(X.ravel(), Y.ravel())]
ref = np.empty((lat.size, lon.size))
for r, la in enumerate(lat):
    for c, lo in enumerate(lon):
        P = Polygon(zip(*to_xy.transform(*regrid._cell_ring(lo, la, grid.spacing / 2, 64))))
        w = np.array([cl.intersection(P).area for cl in cells])
        ref[r, c] = (w * a.ravel()).sum() / w.sum()

src_tr = from_origin(x[0] - 2000, y[-1] + 2000, 4000, 4000)
dst_tr = from_origin(lon[0] - grid.spacing / 2, lat[-1] + grid.spacing / 2, grid.spacing, grid.spacing)


def gdal(method):
    dst = np.full((lat.size, lon.size), np.nan)
    reproject(a[::-1].copy(), dst, src_transform=src_tr, src_crs=crs, dst_transform=dst_tr, dst_crs="EPSG:4326",
              resampling=getattr(Resampling, method), src_nodata=np.nan, dst_nodata=np.nan)
    return dst[::-1]


src_px = g["target_area_m2"].reshape(lat.size, lon.size) / 16e6     # target area in source pixels
results = {"forkairos.regrid (exact overlap)": regrid.regrid_projected(ds, grid)["pr"].values,
           "gdal average": gdal("average"), "gdal sum / area": gdal("sum") / src_px, "gdal bilinear": gdal("bilinear")}
mean = ref.mean()
out = {"gdal": rasterio.__gdal_version__, "rasterio": rasterio.__version__, "target_cells": int(ref.size),
       "reference_mean": round(float(mean), 4)}
for k, v in results.items():
    d = v - ref
    out[k] = {"max_abs_err_rel_to_mean": round(float(np.nanmax(np.abs(d)) / mean), 6),
              "mean_err_rel_to_mean": round(float(np.nanmean(d) / mean), 6)}
print(json.dumps(out, indent=1))
