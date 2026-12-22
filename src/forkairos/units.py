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


def wind_speed_direction(uas: xr.DataArray, vas: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Speed and meteorological direction (degrees, from which the wind blows)."""
    speed = np.hypot(uas, vas)
    direction = (270.0 - np.degrees(np.arctan2(vas, uas))) % 360.0
    return speed, direction


def wind_components(speed: xr.DataArray, direction: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Eastward and northward components from speed and direction (from which it blows)."""
    rad = np.radians(direction)
    return -speed * np.sin(rad), -speed * np.cos(rad)


def saturation_vapour_pressure(t_k: xr.DataArray) -> xr.DataArray:
    """Saturation vapour pressure over water (Pa), Magnus form (Alduchov and Eskridge 1996)."""
    tc = t_k - T0
    return 610.94 * np.exp(17.625 * tc / (tc + 243.04))


def relative_humidity_from_dewpoint(t_k: xr.DataArray, td_k: xr.DataArray) -> xr.DataArray:
    """Relative humidity (%) from temperature and dew point, both in K."""
    rh = 100.0 * saturation_vapour_pressure(td_k) / saturation_vapour_pressure(t_k)
    return rh.clip(0.0, 100.0)


def dewpoint_from_relative_humidity(t_k: xr.DataArray, rh_pct: xr.DataArray) -> xr.DataArray:
    """Dew point (K) from temperature (K) and relative humidity (%)."""
    tc = t_k - T0
    gamma = np.log(np.maximum(rh_pct, 1e-3) / 100.0) + 17.625 * tc / (tc + 243.04)
    return 243.04 * gamma / (17.625 - gamma) + T0
