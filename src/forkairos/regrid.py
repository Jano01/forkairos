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
    if not {"lat", "lon"} <= set(ds.dims):
        raise ValueError("regrid needs a regular lat-lon dataset (dims lat, lon); a projected source "
                         "(dims y, x, e.g. WRF-SAAG) is not supported yet (docs/desarrollo/FUENTES_v03.md)")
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
