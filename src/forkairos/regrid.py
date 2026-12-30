"""Resampling of an intermediate dataset to another regular lat-lon grid (for example the
CR2MET grid), without any physical correction.

Resampling adds no information: a 0.25 degree field on a 0.05 degree grid still has the
detail of 0.25 degree. It is useful to put several products on the same grid (to compare
them, or before a bias correction against a gridded reference such as CR2MET, which is
outside forkairos), or to give CHM more forcing points.

- Precipitation and snowfall (``pr``, ``prsn``): first-order conservative remapping, with
  the exact spherical overlap of the cells. On regular lat-lon grids the overlap is
  separable (latitude band x longitude band), so it is exact and cheap.
- Everything else, the altitude ``orog`` and the pressure-level fields included: bilinear,
  nearest at the edges. Wind speed and direction are recomputed from the interpolated
  components; relative humidity is interpolated directly (dewpoint recomputed from it).
  Temperature and altitude are interpolated alike, so their relation is kept: a model that
  scales by altitude (CHM) sees the same terrain as the product.

A **projected source** (dims ``y``/``x`` regular in metres, 2D ``lat``/``lon`` and a ``crs``
attribute, e.g. WRF-SAAG on its Lambert grid) follows the same rules, in the plane of its
projection (:func:`regrid_projected`):

- each target cell is the lat-lon rectangle with its edges densified, transformed to the
  source projection (pyproj); only target cells entirely inside the source cells are kept;
- ``pr``/``prsn``: first-order conservative, the exact overlap of polygons (shapely) of the
  source squares with each target cell, in the source projection. GDAL's ``average`` and
  ``sum`` resamplings were measured and are **not** conservative on this case (errors up to 39 %
  and 15 % of the mean against the exact overlap, GDAL 3.9.3, 29-dic-2026,
  verification/gdal_conservation.py): they are not used;
- the rest: bilinear in the source's own x/y axes (where the grid is regular) at the target
  centres, nearest within the outer half cell. The wind components of the source must already
  be east/north (the WRF-SAAG adapter rotates them); the turn of "east" between a source and a
  target point is negligible at these distances.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import xarray as xr

from forkairos import schema
from forkairos.units import dewpoint_from_relative_humidity, wind_direction


@dataclass(frozen=True)
class LatLonGrid:
    spacing: float          # degrees
    offset: float = 0.5     # cell centres at (k + offset) * spacing
    label: str = ""


# CR2MET v2.5: 0.05 degree, centres at x.x25 / x.x75 (checked on the CR2MET grid of the
# HRES-MBCn forcing of Courard, 23-dic-2026; readme of CR2MET: "malla regular de 0.05°").
GRIDS = {"cr2met": LatLonGrid(0.05, 0.5, "CR2MET v2.5 (0,05°)")}
CONSERVATIVE = ("pr", "prsn")


def target_axes(ds: xr.Dataset, grid: LatLonGrid) -> tuple[np.ndarray, np.ndarray]:
    """Centres of the ``grid`` cells that lie inside the source domain (the source cells
    with their edges), so nothing is extrapolated."""
    def axis(c):
        c = np.sort(np.asarray(c, dtype="f8"))
        half = (c[1] - c[0]) / 2 if len(c) > 1 else grid.spacing / 2
        lo, hi = c[0] - half, c[-1] + half
        k0 = int(np.ceil(lo / grid.spacing - grid.offset + 0.5 - 1e-9))
        k1 = int(np.floor(hi / grid.spacing - grid.offset - 0.5 + 1e-9))
        return np.round((np.arange(k0, k1 + 1) + grid.offset) * grid.spacing, 10)
    return axis(ds["lat"].values), axis(ds["lon"].values)


def _edges(c: np.ndarray) -> np.ndarray:
    c = np.asarray(c, dtype="f8")
    d = np.diff(c)
    step = d[0] if len(d) else 1.0
    mid = (c[:-1] + c[1:]) / 2
    return np.concatenate([[c[0] - step / 2], mid, [c[-1] + step / 2]])


def _overlap(src_edges: np.ndarray, tgt_edges: np.ndarray, f=lambda x: x) -> np.ndarray:
    """W[t, s] = measure of the overlap of target interval t and source interval s,
    measured with ``f`` (sin(lat) for latitude, so the product is the spherical area)."""
    s_lo, s_hi = np.minimum(src_edges[:-1], src_edges[1:]), np.maximum(src_edges[:-1], src_edges[1:])
    t_lo, t_hi = np.minimum(tgt_edges[:-1], tgt_edges[1:]), np.maximum(tgt_edges[:-1], tgt_edges[1:])
    lo = np.maximum(t_lo[:, None], s_lo[None, :])
    hi = np.minimum(t_hi[:, None], s_hi[None, :])
    return np.where(hi > lo, f(hi) - f(lo), 0.0)


def conservative(da: xr.DataArray, lat: np.ndarray, lon: np.ndarray) -> xr.DataArray:
    """Area-weighted mean of the source cells over each target cell (exact on the sphere)."""
    sin = lambda x: np.sin(np.radians(x))
    wlat = _overlap(_edges(da["lat"].values), _edges(lat), sin)       # (nt_lat, ns_lat)
    wlon = _overlap(_edges(da["lon"].values), _edges(lon))            # (nt_lon, ns_lon)
    area = wlat.sum(1)[:, None] * wlon.sum(1)[None, :]
    rest = [d for d in da.dims if d not in ("lat", "lon")]
    a = da.transpose(*rest, "lat", "lon").values
    out = np.einsum("ia,jb,...ab->...ij", wlat, wlon, a) / area
    coords = {d: da[d] for d in rest if d in da.coords}
    return xr.DataArray(out, dims=(*rest, "lat", "lon"), coords={**coords, "lat": lat, "lon": lon},
                        attrs=da.attrs)


def bilinear(da: xr.DataArray, lat: np.ndarray, lon: np.ndarray) -> xr.DataArray:
    out = da.interp(lat=lat, lon=lon, method="linear")
    if bool(out.isnull().any()) and not bool(da.isnull().any()):
        out = out.fillna(da.sel(lat=lat, lon=lon, method="nearest").assign_coords(lat=lat, lon=lon))
    out.attrs = da.attrs
    return out


def regrid(ds: xr.Dataset, grid: LatLonGrid | str) -> xr.Dataset:
    """``ds`` (intermediate format, dims lat/lon) on ``grid`` (a :class:`LatLonGrid` or a
    key of :data:`GRIDS`)."""
    grid = GRIDS[grid] if isinstance(grid, str) else grid
    if {"y", "x"} <= set(ds.dims) and ds.attrs.get("crs"):
        return regrid_projected(ds, grid)
    if not {"lat", "lon"} <= set(ds.dims):
        raise ValueError("regrid needs a regular lat-lon dataset (dims lat, lon) or a projected one "
                         "(dims y, x with a 'crs' attribute)")
    lat, lon = target_axes(ds, grid)
    if len(lat) == 0 or len(lon) == 0:
        raise ValueError(f"No {grid.spacing} degree cell fits inside the source domain")
    src = ds.sortby("lat").sortby("lon")
    out = xr.Dataset(attrs=dict(ds.attrs))
    derived = {"sfcWindDir", "tdps"}          # sfcWind (mean scalar speed) is interpolated itself
    for v, da in src.data_vars.items():
        if not {"lat", "lon"} <= set(da.dims):
            out[v] = da
        elif v in CONSERVATIVE:
            out[v] = conservative(da, lat, lon)
        elif v in derived and ({"uas", "vas"} <= set(src) if v != "tdps" else {"tas", "hurs"} <= set(src)):
            continue
        else:
            out[v] = bilinear(da, lat, lon)
    if {"uas", "vas"} <= set(out) and "sfcWindDir" in src:
        dirn = wind_direction(out["uas"], out["vas"], out.get("sfcWind"))
        out["sfcWindDir"] = dirn.assign_attrs(src["sfcWindDir"].attrs)
    if "tdps" in src and {"tas", "hurs"} <= set(out):
        out["tdps"] = dewpoint_from_relative_humidity(out["tas"], out["hurs"]).assign_attrs(src["tdps"].attrs)
    for v in out.data_vars:
        if v in src and {"lat", "lon"} <= set(src[v].dims):
            how_ = "conservative" if v in CONSERVATIVE else ("recomputed" if v in derived else "bilinear")
            out[v] = schema.with_history(out[v], f"regrid: {how_} to {grid.label or grid.spacing}",
                                         base=src[v])
    out["lat"].attrs, out["lon"].attrs = src["lat"].attrs, src["lon"].attrs
    out = out.transpose(*[d for d in ("time", "plev", "lat", "lon") if d in out.dims])
    keep = dict(out.attrs)
    out = schema.finalize(out, product=keep.get("product", ""), references=keep.get("references", ""))
    out.attrs = {**keep, **out.attrs, "regridded_to": f"{grid.label or grid.spacing} (forkairos.regrid)"}
    return out


# ----------------------------------------------------------------------------- projected sources

def _cell_ring(lon0: float, lat0: float, half: float, n: int = 16):
    """The edges of a lat-lon cell, ``n`` points per side (they curve in a projection)."""
    t = np.linspace(0.0, 1.0, n, endpoint=False)
    w, e, s, nn = lon0 - half, lon0 + half, lat0 - half, lat0 + half
    lons = np.concatenate([w + (e - w) * t, np.full(n, e), e - (e - w) * t, np.full(n, w)])
    lats = np.concatenate([np.full(n, s), s + (nn - s) * t, np.full(n, nn), nn - (nn - s) * t])
    return lons, lats


def projected_geometry(ds: xr.Dataset, grid: LatLonGrid) -> dict:
    """Target axes, target cell polygons in the source projection and the overlap weights.

    Returns ``lat``, ``lon`` (target axes), ``weights`` (n_target x n_source, rows sum to 1),
    ``target_area_m2`` (planar, in the source projection), ``overlap_m2`` (n_target x n_source)
    and ``to_src`` (the transformer lon/lat -> source x/y)."""
    from pyproj import Transformer
    from shapely import STRtree
    from shapely.geometry import Polygon, box

    x, y = np.asarray(ds["x"].values, "f8"), np.asarray(ds["y"].values, "f8")
    if x.size < 2 or y.size < 2:
        raise ValueError("regrid needs at least 2 x 2 source cells")
    dx, dy = float(np.median(np.diff(x))), float(np.median(np.diff(y)))
    if (np.abs(np.diff(x) - dx).max() > 1e-6 * abs(dx)) or (np.abs(np.diff(y) - dy).max() > 1e-6 * abs(dy)):
        raise ValueError("The projected source is not regular in x/y")
    to_src = Transformer.from_crs("EPSG:4326", ds.attrs["crs"], always_xy=True)
    hx, hy = abs(dx) / 2, abs(dy) / 2
    foot = box(x.min() - hx, y.min() - hy, x.max() + hx, y.max() + hy)
    lat2, lon2 = ds["lat"].values, ds["lon"].values
    sp, half = grid.spacing, grid.spacing / 2

    def axis(lo, hi):
        k0 = int(np.floor(lo / sp - grid.offset)) - 1
        k1 = int(np.ceil(hi / sp - grid.offset)) + 1
        return np.round((np.arange(k0, k1 + 1) + grid.offset) * sp, 10)
    lat_c, lon_c = axis(lat2.min(), lat2.max()), axis(lon2.min(), lon2.max())
    polys = {}
    inside = np.zeros((lat_c.size, lon_c.size), bool)
    for r, la in enumerate(lat_c):
        for c, lo in enumerate(lon_c):
            px, py = to_src.transform(*_cell_ring(lo, la, half))
            poly = Polygon(zip(px, py))
            polys[r, c] = poly
            inside[r, c] = foot.buffer(1e-3).contains(poly)
    # a rectangle of whole cells: drop the outer row or column with the largest share of cells outside
    r0, r1, c0, c1 = 0, lat_c.size, 0, lon_c.size
    while r1 > r0 and c1 > c0 and not inside[r0:r1, c0:c1].all():
        sub = ~inside[r0:r1, c0:c1]
        cand = {"r0": sub[0].mean(), "r1": sub[-1].mean(), "c0": sub[:, 0].mean(), "c1": sub[:, -1].mean()}
        k = max(cand, key=cand.get)
        r0, r1, c0, c1 = r0 + (k == "r0"), r1 - (k == "r1"), c0 + (k == "c0"), c1 - (k == "c1")
    if r1 <= r0 or c1 <= c0:
        raise ValueError(f"No {grid.spacing} degree cell fits inside the projected source domain")
    lat, lon = lat_c[r0:r1], lon_c[c0:c1]
    X, Y = np.meshgrid(x, y)                                   # source cells, (y, x) order
    cells = [box(a - hx, b - hy, a + hx, b + hy) for a, b in zip(X.ravel(), Y.ravel())]
    tree = STRtree(cells)
    ov = np.zeros((lat.size * lon.size, len(cells)))
    area = np.zeros(lat.size * lon.size)
    for k, (r, c) in enumerate((r, c) for r in range(r0, r1) for c in range(c0, c1)):
        p = polys[r, c]
        area[k] = p.area
        for s in tree.query(p):
            ov[k, s] = cells[s].intersection(p).area
    if np.abs(ov.sum(1) / area - 1).max() > 1e-9:
        raise RuntimeError("Target cells not covered by the source cells (overlap does not add up)")
    return {"lat": lat, "lon": lon, "weights": ov / ov.sum(1, keepdims=True), "overlap_m2": ov,
            "target_area_m2": area, "to_src": to_src}


def regrid_projected(ds: xr.Dataset, grid: LatLonGrid | str) -> xr.Dataset:
    """A projected intermediate dataset (dims y/x, ``crs``) on the regular lat-lon ``grid``."""
    grid = GRIDS[grid] if isinstance(grid, str) else grid
    g = projected_geometry(ds, grid)
    lat, lon, W = g["lat"], g["lon"], g["weights"]
    LO, LA = np.meshgrid(lon, lat)
    tx, ty = g["to_src"].transform(LO, LA)
    tx = xr.DataArray(tx, dims=("lat", "lon"))
    ty = xr.DataArray(ty, dims=("lat", "lon"))
    src = ds.drop_vars([c for c in ("lat", "lon") if c in ds.coords])
    derived = {"sfcWindDir", "tdps"}
    out = xr.Dataset(attrs=dict(ds.attrs))
    for v, da in src.data_vars.items():
        if not {"y", "x"} <= set(da.dims):
            out[v] = da
            continue
        if v in derived and ({"uas", "vas"} <= set(src) if v != "tdps" else {"tas", "hurs"} <= set(src)):
            continue        # recomputed below: an undefined direction (calm) in the source does not matter
        if bool(da.isnull().any()):
            raise ValueError(f"{v} has missing values in the projected source: regrid refuses to spread them")
        rest = [d for d in da.dims if d not in ("y", "x")]
        if v in CONSERVATIVE:
            a = da.transpose(*rest, "y", "x").values
            vals = a.reshape(*a.shape[:-2], -1) @ W.T
            res = xr.DataArray(vals.reshape(*a.shape[:-2], lat.size, lon.size), dims=(*rest, "lat", "lon"),
                               coords={d: da[d] for d in rest if d in da.coords})
            how = "conservative (exact polygon overlap in the source projection)"
        else:
            res = da.interp(y=ty, x=tx, method="linear")
            if bool(res.isnull().any()):
                res = res.fillna(da.sel(y=ty, x=tx, method="nearest"))
            how = "bilinear in the source x/y"
        res = res.drop_vars([c for c in ("y", "x") if c in res.coords]).assign_coords(lat=lat, lon=lon)
        out[v] = schema.with_history(res.assign_attrs(da.attrs), f"regrid: {how} to {grid.label or grid.spacing}",
                                     base=da)
    if {"uas", "vas"} <= set(out) and "sfcWindDir" in src:
        dirn = wind_direction(out["uas"], out["vas"], out.get("sfcWind"))
        out["sfcWindDir"] = schema.with_history(dirn.assign_attrs(src["sfcWindDir"].attrs),
                                                "regrid: recomputed from the regridded uas/vas", base=src["sfcWindDir"])
    if "tdps" in src and {"tas", "hurs"} <= set(out):
        td = dewpoint_from_relative_humidity(out["tas"], out["hurs"]).assign_attrs(src["tdps"].attrs)
        out["tdps"] = schema.with_history(td, "regrid: recomputed from the regridded tas/hurs", base=src["tdps"])
    out["lat"].attrs = {"standard_name": "latitude", "units": "degrees_north"}
    out["lon"].attrs = {"standard_name": "longitude", "units": "degrees_east"}
    out = out.transpose(*[d for d in ("time", "plev", "lat", "lon") if d in out.dims])
    keep = {k: v for k, v in ds.attrs.items() if k != "crs"}
    out = schema.finalize(out, product=keep.get("product", ""), references=keep.get("references", ""))
    out.attrs = {**keep, **out.attrs, "regridded_from_crs": ds.attrs["crs"],
                 "regridded_to": f"{grid.label or grid.spacing} (forkairos.regrid, projected source)"}
    out.attrs.pop("crs", None)
    return out
