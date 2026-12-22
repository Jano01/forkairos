"""Solar geometry for terrain corrections of shortwave radiation.

Declination and equation of time from Spencer (1971) Fourier series, as in the
NOAA/Iqbal (1983) formulation. Accuracy (~0.01 rad) is ample for hourly forcing.
Angles in radians unless the name says otherwise.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

SOLAR_CONSTANT = 1361.0  # W m-2 (Kopp and Lean 2011)


def _day_angle(times: pd.DatetimeIndex) -> np.ndarray:
    doy = times.dayofyear.to_numpy()
    hour = (times.hour + times.minute / 60 + times.second / 3600).to_numpy()
    return 2 * np.pi * (doy - 1 + (hour - 12) / 24) / 365.0


def declination(times: pd.DatetimeIndex) -> np.ndarray:
    g = _day_angle(times)
    return (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g)
            + 0.000907 * np.sin(2 * g) - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))


def equation_of_time_min(times: pd.DatetimeIndex) -> np.ndarray:
    g = _day_angle(times)
    return 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                     - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))


def earth_sun_factor(times: pd.DatetimeIndex) -> np.ndarray:
    """(r0/r)^2, eccentricity correction of the solar constant."""
    g = _day_angle(times)
    return (1.000110 + 0.034221 * np.cos(g) + 0.001280 * np.sin(g)
            + 0.000719 * np.cos(2 * g) + 0.000077 * np.sin(2 * g))


def position(times: pd.DatetimeIndex, lat_deg: np.ndarray, lon_deg: np.ndarray):
    """Solar zenith and azimuth for UTC ``times`` (n) at points (m) -> arrays (n, m).

    Azimuth is measured clockwise from north (0 = N, pi/2 = E).
    """
    times = pd.DatetimeIndex(times)
    lat = np.radians(np.asarray(lat_deg, dtype="float64")).ravel()[None, :]
    lon = np.asarray(lon_deg, dtype="float64").ravel()[None, :]
    decl = declination(times)[:, None]
    eot = equation_of_time_min(times)[:, None]
    minutes = (times.hour * 60 + times.minute + times.second / 60).to_numpy()[:, None]
    true_solar = minutes + eot + 4.0 * lon
    hour_angle = np.radians(true_solar / 4.0 - 180.0)

    cos_z = np.sin(lat) * np.sin(decl) + np.cos(lat) * np.cos(decl) * np.cos(hour_angle)
    cos_z = np.clip(cos_z, -1.0, 1.0)
    zenith = np.arccos(cos_z)
    sin_z = np.maximum(np.sin(zenith), 1e-9)
    cos_az = (np.sin(decl) - np.sin(lat) * cos_z) / (np.cos(lat) * sin_z)
    az = np.arccos(np.clip(cos_az, -1.0, 1.0))
    azimuth = np.where(hour_angle > 0, 2 * np.pi - az, az)   # afternoon: west of north
    return zenith, azimuth


def interval_mean_position(time_end: pd.DatetimeIndex, lat_deg, lon_deg, step_s: float = 3600.0,
                           n_sub: int = 6):
    """Mean cos(zenith) over each interval ending at ``time_end`` (fluxes are interval means),
    and the zenith/azimuth at the interval midpoint.

    Returns ``cos_z_mean`` (clipped at 0: night counts as 0), ``zenith_mid``, ``azimuth_mid``.
    """
    time_end = pd.DatetimeIndex(time_end)
    offsets = (np.arange(n_sub) + 0.5) / n_sub * step_s - step_s
    acc = None
    for off in offsets:
        z, _ = position(time_end + pd.to_timedelta(off, unit="s"), lat_deg, lon_deg)
        c = np.maximum(np.cos(z), 0.0)
        acc = c if acc is None else acc + c
    zen_mid, az_mid = position(time_end - pd.to_timedelta(step_s / 2, unit="s"), lat_deg, lon_deg)
    return acc / n_sub, zen_mid, az_mid


def toa_horizontal(time_end: pd.DatetimeIndex, cos_z_mean: np.ndarray) -> np.ndarray:
    """Mean top-of-atmosphere irradiance on a horizontal plane over each interval (W m-2)."""
    return SOLAR_CONSTANT * earth_sun_factor(pd.DatetimeIndex(time_end))[:, None] * cos_z_mean
