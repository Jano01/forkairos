"""Unit conversions into the canonical units, and derived variables.

Conversions are explicit (a table, not a units library) so that every adapter
states what it assumes. Accumulations need the length of the accumulation
interval: an hourly ERA5 ``tp`` in metres becomes a flux by dividing by 3600 s.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

WATER_DENSITY = 1000.0  # kg m-3
T0 = 273.15             # K


def to_canonical(da: xr.DataArray, units: str, interval_s: float | None = None) -> xr.DataArray:
    """Convert ``da`` from ``units`` to the canonical unit of its quantity.

    Parameters
    ----------
    units      : units of the input. Accumulated units (``m``, ``mm``, ``J m-2``)
                 require ``interval_s``, the length of the accumulation interval.
    interval_s : seconds over which an accumulated value was summed.
    """
    u = units.strip()
    accum = {
        "m": WATER_DENSITY,          # m of water per interval -> kg m-2 per interval
        "m of water equivalent": WATER_DENSITY,
        "mm": 1.0,                   # mm = kg m-2
        "kg m-2": 1.0,
        "J m-2": 1.0,                # J m-2 per interval -> W m-2 after / interval
    }
    rates = {
        "K": (1.0, 0.0), "degC": (1.0, T0), "C": (1.0, T0), "°C": (1.0, T0),
        "Pa": (1.0, 0.0), "hPa": (100.0, 0.0), "kPa": (1000.0, 0.0),
        "m s-1": (1.0, 0.0), "m/s": (1.0, 0.0), "km h-1": (1 / 3.6, 0.0), "km/h": (1 / 3.6, 0.0),
        "W m-2": (1.0, 0.0),
        "kg m-2 s-1": (1.0, 0.0), "mm s-1": (1.0, 0.0),
        "mm h-1": (1 / 3600, 0.0), "mm/h": (1 / 3600, 0.0), "mm/hr": (1 / 3600, 0.0),
        "mm d-1": (1 / 86400, 0.0), "mm/day": (1 / 86400, 0.0),
        "%": (1.0, 0.0), "1": (1.0, 0.0), "0-1": (1.0, 0.0),
        "K m-1": (1.0, 0.0), "C/m": (1.0, 0.0), "degC m-1": (1.0, 0.0), "K km-1": (1e-3, 0.0),
        "degree": (1.0, 0.0), "degrees": (1.0, 0.0), "°": (1.0, 0.0), "m": (1.0, 0.0),
    }
    if u in accum and interval_s is not None:
        return da * accum[u] / float(interval_s)
    if u in rates:
        scale, offset = rates[u]
        return da * scale + offset
    if u in accum:
        raise ValueError(f"Units {u!r} are an accumulation: pass interval_s (seconds).")
    raise ValueError(f"No conversion known for units {u!r}.")


# below this magnitude of the (mean) wind vector its direction is undefined (NaN): m s-1, and
# as a fraction of the mean scalar speed when one is given
CALM_VECTOR_MS = 0.01
CALM_VECTOR_FRACTION = 0.01


def wind_direction(uas: xr.DataArray, vas: xr.DataArray, speed: xr.DataArray | None = None) -> xr.DataArray:
    """Meteorological direction (degrees, from which the wind blows) of the vector (uas, vas).

    Undefined (NaN) where the vector is practically null: below ``CALM_VECTOR_MS`` or, with
    the mean scalar ``speed``, below ``CALM_VECTOR_FRACTION`` of it (components that cancel
    when averaged). No direction is invented there."""
    mag = np.hypot(uas, vas)
    calm = mag < CALM_VECTOR_MS
    if speed is not None:
        calm = calm | (mag < CALM_VECTOR_FRACTION * speed)
    direction = (270.0 - np.degrees(np.arctan2(vas, uas))) % 360.0
    return direction.where(~calm)


def wind_speed_direction(uas: xr.DataArray, vas: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Speed (magnitude of the vector) and meteorological direction (NaN when calm)."""
    return np.hypot(uas, vas), wind_direction(uas, vas)


def wind_components(speed: xr.DataArray, direction: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Eastward and northward components from speed and direction (from which it blows)."""
    rad = np.radians(direction)
    return -speed * np.sin(rad), -speed * np.cos(rad)


def saturation_vapour_pressure(t_k: xr.DataArray) -> xr.DataArray:
    """Saturation vapour pressure over water (Pa), Magnus form (Alduchov and Eskridge 1996)."""
    tc = t_k - T0
    return 610.94 * np.exp(17.625 * tc / (tc + 243.04))


def ifs_saturation(t_k, phase: str = "mixed"):
    """IFS saturation vapour pressure (Pa) over ``"water"``, ``"ice"`` or the IFS ``"mixed"``
    phase: water above 0 C, ice below -23 C, a quadratic blend in between (IFS Cy41r2
    documentation, Part IV, sect. 7.2.1). ECMWF relative humidity on pressure levels (CDS
    ``relative_humidity``, Open Data ``r``) is relative to the mixed phase."""
    t0, ti = 273.16, 250.16
    esw = 611.21 * np.exp(17.502 * (t_k - t0) / (t_k - 32.19))
    if phase == "water":
        return esw
    esi = 611.21 * np.exp(22.587 * (t_k - t0) / (t_k + 0.7))
    if phase == "ice":
        return esi
    alpha = np.clip((t_k - ti) / (t0 - ti), 0.0, 1.0) ** 2
    return alpha * esw + (1 - alpha) * esi


def relative_humidity_mixed_to_water(hur_mixed, t_k):
    """Relative humidity over liquid water (%) from an ECMWF relative humidity relative to the
    IFS mixed phase: the same vapour pressure, divided by the saturation over water.

    forkairos's ``hurs`` and ``hur`` are relative to liquid water (WMO convention), as the
    snow models read them: MuSA's FSM2 driver turns RH into specific humidity with the
    saturation over water at every temperature (``FSM2_DRIVE.F90``, MuSA v2.5.1). Below
    0 C the mixed-phase value is higher: at -20 C, 100 % of the mixed phase is ~82 %
    over water."""
    return hur_mixed * ifs_saturation(t_k, "mixed") / ifs_saturation(t_k, "water")


def relative_humidity_from_dewpoint(t_k: xr.DataArray, td_k: xr.DataArray) -> xr.DataArray:
    """Relative humidity (%) from temperature and dew point, both in K."""
    rh = 100.0 * saturation_vapour_pressure(td_k) / saturation_vapour_pressure(t_k)
    return rh.clip(0.0, 100.0)


def dewpoint_from_relative_humidity(t_k: xr.DataArray, rh_pct: xr.DataArray) -> xr.DataArray:
    """Dew point (K) from temperature (K) and relative humidity (%).

    Air with no water vapour (``rh_pct`` <= 0) has no dew point: NaN there (it used to be the
    value at 0.001 %, which has no physical meaning). Very dry air gives very low dew points
    (below 173 K, the lower bound of the validation, under about 0.001 % at -20 °C)."""
    tc = t_k - T0
    rh = xr.where(rh_pct > 0, rh_pct, np.nan) if isinstance(rh_pct, xr.DataArray) else \
        np.where(np.asarray(rh_pct) > 0, rh_pct, np.nan)
    gamma = np.log(rh / 100.0) + 17.625 * tc / (tc + 243.04)
    return 243.04 * gamma / (17.625 - gamma) + T0


def fill_forward_backward(da, dim: str):
    """The last defined value along ``dim`` (the next one before the first), as
    ``da.ffill(dim).bfill(dim)`` but in plain numpy: xarray's version needs bottleneck or
    numbagg, which forkairos does not require. A series with no defined value stays NaN."""
    ax = da.get_axis_num(dim)
    a = np.moveaxis(np.asarray(da.values, dtype=float), ax, -1)

    def forward(x):
        idx = np.where(np.isnan(x), 0, np.arange(x.shape[-1]))
        np.maximum.accumulate(idx, axis=-1, out=idx)
        return np.take_along_axis(x, idx, axis=-1)

    a = forward(forward(a)[..., ::-1])[..., ::-1]
    return da.copy(data=np.moveaxis(a, -1, ax))
