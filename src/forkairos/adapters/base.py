"""Pieces shared by all adapters: grid normalisation, domain subsetting, derived variables.

An adapter only crops, renames and converts units. It never corrects bias and
never scales to the terrain: that is :mod:`forkairos.scaling`, applied the same
way to every product.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import units, vocabulary
from forkairos.domain import Domain
from forkairos.provenance import Provenance


@dataclass
class Fetched:
    """What an adapter returns: the intermediate dataset and its provenance so far."""
    ds: xr.Dataset
    provenance: Provenance


def regular_latlon(ds: xr.DataArray | xr.Dataset, lat: str, lon: str, y: str, x: str,
                   tol: float = 1e-4) -> xr.Dataset:
    """Turn a grid with 2D lat/lon (dims ``y``, ``x``) into 1D ``lat``/``lon`` when it is regular.

    Raises if the 2D coordinates are not separable within ``tol`` degrees:
    such grids must stay as ``(y, x)`` with 2D coordinates.
    """
    lat2d, lon2d = np.asarray(ds[lat]), np.asarray(ds[lon])
    lat1d, lon1d = lat2d[:, 0], lon2d[0, :]
    if np.abs(lat2d - lat1d[:, None]).max() > tol or np.abs(lon2d - lon1d[None, :]).max() > tol:
        raise ValueError("2D lat/lon are not a regular lat-lon grid")
    out = ds.drop_vars([lat, lon]) if lat in ds.variables else ds
    out = out.drop_vars([c for c in (y, x) if c in out.coords])
    out = out.rename({y: "lat", x: "lon"}).assign_coords(lat=lat1d.astype("float64"),
                                                          lon=lon1d.astype("float64"))
    return out


def normalise_lon(ds: xr.Dataset) -> xr.Dataset:
    """Longitudes in [-180, 180), ascending; latitudes ascending."""
    if "lon" in ds.dims:
        lon = ((ds["lon"] + 180.0) % 360.0) - 180.0
        ds = ds.assign_coords(lon=lon).sortby("lon")
    if "lat" in ds.dims:
        ds = ds.sortby("lat")
    return ds


def period_bounds(start: str | None, end: str | None) -> tuple[pd.Timestamp | None, pd.Timestamp | None, bool]:
    """Time-stamp window of the period asked for.

    Fluxes are labelled at the **end** of their interval, so a day ``D`` given as a
    date (``"YYYY-MM-DD"``) is the physical period ``[D 00:00, D+1 00:00)``: its stamps
    are ``D 00:00 < t <= D+1 00:00`` (hourly: ``D 01:00 .. D+1 00:00``; 3-hourly:
    ``D 03:00 .. D+1 00:00``). Every adapter selects this window, so the same dates give
    the same 24 hours whatever the product. Full time stamps are taken as stamps,
    inclusive. Returns ``(lower, upper, lower_inclusive)``.
    """
    lower = upper = None
    inclusive = True
    if start:
        lower = pd.Timestamp(start)
        inclusive = len(str(start)) > 10
    if end:
        upper = pd.Timestamp(end) + (pd.Timedelta(days=1) if len(str(end)) <= 10 else pd.Timedelta(0))
    return lower, upper, inclusive


def select_period(ds: xr.Dataset, start: str | None, end: str | None) -> xr.Dataset:
    """Keep the time stamps of :func:`period_bounds` (dates: ``start 00:00 < t <= end+1 00:00``)."""
    lower, upper, inclusive = period_bounds(start, end)
    t = pd.DatetimeIndex(ds["time"].values)
    keep = np.ones(t.size, dtype=bool)
    if lower is not None:
        keep &= (t >= lower) if inclusive else (t > lower)
    if upper is not None:
        keep &= t <= upper
    return ds.isel(time=np.where(keep)[0])


def select_domain(ds: xr.Dataset, domain: Domain, pad_cells: int = 1) -> xr.Dataset:
    """Cells whose extent overlaps the domain box, plus ``pad_cells`` around it.

    Overlap (not "centre inside") guarantees at least one cell for a domain
    smaller than a cell. The padding keeps the neighbours that horizontal
    interpolation needs at the edges of the domain.
    """
    west, south, east, north = domain.bbox
    lat, lon = ds["lat"].values, ds["lon"].values
    dlat = float(np.median(np.diff(lat))) if lat.size > 1 else 0.0
    dlon = float(np.median(np.diff(lon))) if lon.size > 1 else 0.0
    hlat, hlon = (0.5 + pad_cells) * dlat, (0.5 + pad_cells) * dlon
    ilat = np.where((lat + hlat > south) & (lat - hlat < north))[0]
    ilon = np.where((lon + hlon > west) & (lon - hlon < east))[0]
    if ilat.size == 0 or ilon.size == 0:
        raise ValueError(f"No grid cell of the product falls in {domain!r}: "
                         f"product covers lat {lat.min():.3f}..{lat.max():.3f}, "
                         f"lon {lon.min():.3f}..{lon.max():.3f}")
    return ds.isel(lat=slice(ilat[0], ilat[-1] + 1), lon=slice(ilon[0], ilon[-1] + 1))


def static_from_time(da: xr.DataArray, time_dim: str = "time", tol: float = 1e-3) -> xr.DataArray:
    """Collapse a field that some products repeat at every time step (e.g. cell altitude).

    Checks the first, middle and last steps before collapsing; raises if the field changes.
    """
    if time_dim not in da.dims:
        return da
    n = da.sizes[time_dim]
    first = da.isel({time_dim: 0})
    for i in sorted({n // 2, n - 1}):
        if float(np.abs(da.isel({time_dim: i}) - first).max()) > tol:
            raise ValueError(f"{da.name!r} varies in time: it cannot be used as a static field")
    return first.drop_vars(time_dim, errors="ignore")


def complete_derived(ds: xr.Dataset) -> xr.Dataset:
    """Add the variables that can be derived exactly from the others.

    - ``hurs`` from ``tas`` and ``tdps`` (and ``tdps`` from ``tas`` and ``hurs``);
    - ``sfcWind``/``sfcWindDir`` from ``uas``/``vas``, and the reverse.
    """
    ds = ds.copy()
    if "hurs" not in ds and {"tas", "tdps"} <= set(ds.data_vars):
        ds["hurs"] = units.relative_humidity_from_dewpoint(ds["tas"], ds["tdps"])
    if "tdps" not in ds and {"tas", "hurs"} <= set(ds.data_vars):
        ds["tdps"] = units.dewpoint_from_relative_humidity(ds["tas"], ds["hurs"])
    if "sfcWind" not in ds and {"uas", "vas"} <= set(ds.data_vars):
        ds["sfcWind"], ds["sfcWindDir"] = units.wind_speed_direction(ds["uas"], ds["vas"])
    if "uas" not in ds and {"sfcWind", "sfcWindDir"} <= set(ds.data_vars):
        ds["uas"], ds["vas"] = units.wind_components(ds["sfcWind"], ds["sfcWindDir"])
    return ds


# Largest negative value treated as numerical noise, per non-negative flux.
NEGATIVE_TOLERANCE = {"pr": 1e-6, "prsn": 1e-6, "rsds": 5.0, "rlds": 5.0}  # kg m-2 s-1 / W m-2


def clip_small_negatives(ds: xr.Dataset, provenance: Provenance) -> xr.Dataset:
    """Set to 0 the slightly negative values of non-negative fluxes, and record how many.

    Products carry such noise (ERA5 accumulations; HRES-MBCn ``Qsi`` down to
    -0.1 W m-2). Values below ``-NEGATIVE_TOLERANCE`` are left untouched, so
    that :func:`forkairos.schema.validate` still reports them as errors.
    """
    ds = ds.copy()
    for name, tol in NEGATIVE_TOLERANCE.items():
        if name not in ds:
            continue
        da = ds[name]
        noise = (da < 0) & (da >= -tol)
        n = int(noise.sum())
        if n:
            provenance.notes.append(
                f"{name}: {n} values between {-tol:g} and 0 set to 0 "
                f"({100 * n / da.size:.3f} %; minimum {float(da.min()):.4g})")
            ds[name] = da.where(~noise, 0.0)
    return ds


def order_dims(ds: xr.Dataset) -> xr.Dataset:
    """Canonical dimension order: time first, then the spatial dims."""
    for name in ds.data_vars:
        dims = ds[name].dims
        target = tuple(d for d in ("time", "plev", "lat", "lon", "y", "x", "point") if d in dims)
        if dims != target and set(dims) == set(target):
            ds[name] = ds[name].transpose(*target)
    return ds


def keep_canonical(ds: xr.Dataset, variables: list[str] | None) -> xr.Dataset:
    """Keep the requested canonical variables (all known ones if None) plus ``orog``."""
    known = [v for v in ds.data_vars if v in vocabulary.VARIABLES]
    if variables is not None:
        missing = [v for v in variables if v not in ds]
        if missing:
            raise KeyError(f"Variables not provided by this product: {missing}")
        known = [v for v in known if v in variables or v == "orog"]
    return ds[known]
