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


# What each provider delivers and how forkairos reads it. [C] checked against the provider's
# documentation or data, [H] assumed. Recorded in the provenance (config.conventions).
_IFS_R = ("IFS mixed phase (water above 0 C, ice below -23 C, quadratic between), converted to liquid "
          "water")
CONVENTIONS = {
    "era5": {
        "hurs": "derived from the 2 m dew point over liquid water [C]",
        "hur": _IFS_R + " [C: ERA5 documentation]",
        "accumulations": "sums over the hour ending at valid_time [C]",
        "radiation": "downward fluxes accumulated over the hour, turned into hour means [C]",
        "heights": "temperature and dew point at 2 m, wind at 10 m [C]",
        "ps": "surface pressure sp of the model [C]",
        "native_resolution": "0.25 deg, hourly",
        "provider_corrections": "none (reanalysis)",
    },
    "era5_arco": {
        "hurs": "derived from the 2 m dew point over liquid water [C]",
        "hur": "derived by forkairos from specific humidity with the IFS mixed phase, converted to liquid "
               "water [C: same code]",
        "accumulations": "as ERA5 on the CDS; checked equal to the CDS [C]",
        "radiation": "as ERA5 [C]",
        "heights": "2 m, 10 m [C]",
        "native_resolution": "0.25 deg, hourly",
        "provider_corrections": "none (copy of ERA5)",
        "ps": "surface_pressure of ERA5 [C]",
    },
    "ecmwf_open": {
        "hurs": "derived from the 2 m dew point over liquid water [C]",
        "hur": _IFS_R + " [C: GRIB paramId 157 'Relative humidity', as ERA5, read in an Open Data file "
               "on 29-dic-2026; H: computed with the same mixed phase as ERA5]",
        "accumulations": "accumulated from the run start, differenced per 3 h step [C]",
        "radiation": "as the accumulations [C]",
        "heights": "2 m, 10 m [C]",
        "native_resolution": "0.25 deg (and 0.1 deg from 21-oct-2026), 3-hourly forecast",
        "provider_corrections": "none (forecast)",
        "ps": "sp of the forecast [C]",
    },
    "open_meteo": {
        "hurs": "relative_humidity_2m as given by Open-Meteo: over liquid water for the era5 model [C: "
                "consistent with Magnus over water from its own T and Td, 29-dic-2026]; other models [H]",
        "hur": "as given by Open-Meteo; convention not verified, not used for scaling [H]",
        "accumulations": "hourly values for the preceding hour [C for era5: equal to ARCO ERA5 at the same "
                         "stamps in a frontal event (Río Toro, 16-21 Jul 2026, rain in 98 % of the hours): "
                         "RMSE 0.029 mm/h, the 0.1 mm rounding of Open-Meteo, against 0.33 mm/h shifted "
                         "one hour, 29-dic-2026; other models H]",
        "radiation": "shortwave_radiation, mean over the preceding hour [C for era5: equal to ARCO ERA5 at the "
                     "same stamps, up to 190 W m-2 off when shifted one hour, 29-dic-2026; other models H]",
        "ps": "surface_pressure computed by Open-Meteo, not the model's: for era5 2.5-3.5 hPa below ERA5 sp "
              "on average, up to 12 hPa [C, 29-dic-2026]",
        "heights": "2 m, 10 m [C]",
        "native_resolution": "the model's grid (nodes requested exactly, elevation=nan)",
        "provider_corrections": "Open-Meteo's own downscaling switched off (elevation=nan) [C]",
    },
    "wrf_saag": {
        "hurs": "derived by forkairos over liquid water from Q2 (mixing ratio), PSFC and T2 with Magnus [C: Q2 "
                "is 'QV at 2 M' in the files, 29-dic-2026]",
        "hur": "not read (2D files only)",
        "accumulations": "PREC_ACC_NC/SNOW_ACC_NC: mm over PREC_ACC_DT = 60 min, CU_PHYSICS = 0 so total "
                         "precipitation [C: file attributes, 29-dic-2026]; the hour ending at the stamp [C: at El Yeso, "
                         "2020-07-04, PREC_ACC_NC(t) equals the growth of SNOW from t-1 to t with RMSE "
                         "0.013 mm, 1.4 mm shifted one hour; verification/results/wrf_saag_live.json]",
        "radiation": "ACSWDNB/ACLWDNB + bucket counters x BUCKET_J, differenced hour by hour: mean over the hour "
                     "ending at the stamp [C: around noon of 2020-07-04 at El Yeso it matches the mean of "
                     "SWDOWN at the ends of the same hour, RMSE 32 W m-2, against 97-108 shifted]",
        "wind": "U10/V10 grid-relative, rotated with COSALPHA/SINALPHA: Ue = U cos a - V sin a, "
                "Ve = U sin a + V cos a [C: the angle a equals the direction of the grid x axis measured "
                "from XLAT/XLONG within 0.04 degree, El Yeso]",
        "heights": "T2/Q2 at 2 m, U10/V10 at 10 m [C: variable descriptions]",
        "ps": "PSFC of the model [C]",
        "native_resolution": "4 km Lambert conformal (WRF mass grid), hourly [C: forkairos Lambert "
                             "coordinates match XLAT/XLONG within 2.3 m]",
        "provider_corrections": "none (dynamical downscaling of ERA5)",
    },
    "local": {
        "hurs": "as declared in the specification (convention not verified unless derived from a dew point)",
        "hur": "not read by the local adapter",
        "accumulations": "accumulation_label of the specification",
        "radiation": "as declared in the specification",
        "heights": "not stated by the specification",
        "ps": "as declared in the specification",
        "native_resolution": "the file's grid",
        "provider_corrections": "per variable in the specification (history: bias_corrected_external ...)",
    },
}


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


def expected_times(start: str | None, end: str | None, step: pd.Timedelta,
                   first: pd.Timestamp | None = None, last: pd.Timestamp | None = None) -> pd.DatetimeIndex:
    """Every time stamp the period asked for must have, at ``step`` (end-of-interval labels).

    Dates mean whole days (:func:`period_bounds`): with an hourly step ``D 01:00 .. E+1
    00:00``; 3-hourly ``D 03:00 .. E+1 00:00``. A missing ``start`` or ``end`` is taken
    from ``first`` / ``last`` (the data), so an open period checks only the inside."""
    lower, upper, inclusive = period_bounds(start, end)
    step = pd.Timedelta(step)
    if lower is None:
        lower, inclusive = first, True
    if upper is None:
        upper = last
    if lower is None or upper is None:
        return pd.DatetimeIndex([])
    t0 = lower if inclusive else lower + step
    return pd.date_range(t0, upper, freq=step)


def coverage_problems(times, expected: pd.DatetimeIndex) -> list[str]:
    """What is wrong with ``times`` against the ``expected`` stamps (empty list: complete)."""
    t = pd.DatetimeIndex(times)
    out = []
    if t.has_duplicates:
        out.append(f"{int(t.duplicated().sum())} duplicated time stamp(s)")
    t = t.unique()
    if len(expected) == 0:
        return out + (["no time stamps expected"] if len(t) else [])
    missing = expected.difference(t)
    extra = t.difference(expected)
    if len(t) == 0:
        return out + [f"no data; expected {len(expected)} stamps {expected[0]} .. {expected[-1]}"]
    if t[0] > expected[0]:
        out.append(f"starts at {t[0]}, expected {expected[0]}")
    if t[-1] < expected[-1]:
        out.append(f"ends at {t[-1]}, expected {expected[-1]}")
    if len(missing):
        days = sorted({str((m - pd.Timedelta(seconds=1)).date()) for m in missing})
        out.append(f"{len(missing)} of {len(expected)} stamps missing (days {days[0]}..{days[-1]}, "
                   f"{len(days)} day(s) incomplete)")
    if len(extra):
        out.append(f"{len(extra)} stamp(s) off the {expected.freq or 'expected'} grid or outside the period")
    return out


def require_period(ds: xr.Dataset, start: str | None, end: str | None, step,
                   what: str = "the product") -> xr.Dataset:
    """Fail unless ``ds`` has exactly the stamps of the period at ``step``; record the period.

    A regular but incomplete time axis is not valid: missing first or last intervals, gaps,
    incomplete days and duplicates all raise. The physical period is written to the ACDD
    attributes ``time_coverage_start`` / ``time_coverage_end`` (interval bounds, not stamps)
    and ``time_coverage_resolution``, which :func:`forkairos.schema.validate` checks again."""
    step = pd.Timedelta(step)
    t = pd.DatetimeIndex(ds["time"].values)
    exp = expected_times(start, end, step, first=t[0] if len(t) else None, last=t[-1] if len(t) else None)
    problems = coverage_problems(t, exp)
    if problems:
        raise ValueError(f"Incomplete period in {what} for {start or '(start of data)'}.."
                         f"{end or '(end of data)'} at {_iso_duration(step)}: " + "; ".join(problems))
    ds = ds.copy()
    ds.attrs.update(time_coverage_start=(exp[0] - step).isoformat(),
                    time_coverage_end=exp[-1].isoformat(),
                    time_coverage_resolution=_iso_duration(step))
    return ds


def _iso_duration(step: pd.Timedelta) -> str:
    s = int(pd.Timedelta(step).total_seconds())
    if s % 3600 == 0:
        return f"PT{s // 3600}H"
    if s % 60 == 0:
        return f"PT{s // 60}M"
    return f"PT{s}S"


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


def complete_derived(ds: xr.Dataset, dewpoint: bool = True) -> xr.Dataset:
    """Add the variables that can be derived exactly from the others.

    - ``hurs`` from ``tas`` and ``tdps`` (and ``tdps`` from ``tas`` and ``hurs``, unless
      ``dewpoint`` is False);
    - ``sfcWind``/``sfcWindDir`` from ``uas``/``vas``, and the reverse.
    """
    from forkairos.schema import with_history
    ds = ds.copy()
    der = lambda da, how: with_history(da, f"derived: {how}", base=xr.DataArray())
    if "hurs" not in ds and {"tas", "tdps"} <= set(ds.data_vars):
        ds["hurs"] = der(units.relative_humidity_from_dewpoint(ds["tas"], ds["tdps"]),
                         "from tas and tdps, Magnus over water")
        ds.attrs["forkairos_hurs_basis"] = "liquid water (derived from the 2 m dew point with Magnus over water)"
    elif "hurs" in ds and "forkairos_hurs_basis" not in ds.attrs:
        ds.attrs["forkairos_hurs_basis"] = "as given by the product (convention not verified)"
    if dewpoint and "tdps" not in ds and {"tas", "hurs"} <= set(ds.data_vars):
        ds["tdps"] = der(units.dewpoint_from_relative_humidity(ds["tas"], ds["hurs"]), "from tas and hurs")
    if "sfcWind" not in ds and {"uas", "vas"} <= set(ds.data_vars):
        spd, dirn = units.wind_speed_direction(ds["uas"], ds["vas"])
        ds["sfcWind"], ds["sfcWindDir"] = der(spd, "from uas and vas"), der(dirn, "from uas and vas")
    if "uas" not in ds and {"sfcWind", "sfcWindDir"} <= set(ds.data_vars):
        u, v = units.wind_components(ds["sfcWind"], ds["sfcWindDir"])
        ds["uas"], ds["vas"] = der(u, "from sfcWind and sfcWindDir"), der(v, "from sfcWind and sfcWindDir")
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
