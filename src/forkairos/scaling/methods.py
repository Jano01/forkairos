"""Physical scaling methods, one per variable. All inputs and outputs in canonical units.

``*_s`` = value of the source field interpolated to the target (at the source
cell altitude ``z_s``); ``*_t`` = value at the target altitude ``z_t``.

References (DOIs checked in Crossref, 29-dic-2026; the manual lists them all):
- Erbs, Klein and Duffie (1982), doi:10.1016/0038-092X(82)90302-4 (diffuse fraction).
- Konzelmann et al. (1994), doi:10.1016/0921-8181(94)90013-2 (clear-sky emissivity).
- Fiddes and Gruber (2014), doi:10.5194/gmd-7-387-2014 (TopoSCALE; the vertical
  interpolation from pressure levels and the longwave cloud term follow it).
- Crawford and Duchon (1999), doi:10.1175/1520-0450(1999)038<0474:AIPFEE>2.0.CO;2 (cloud
  fraction from the solar ratio; adapted here to daily means, see the function).
- Allen et al. (1998), FAO-56, eq. 37 (clear-sky shortwave, 0.75 + 2e-5 z).
- Dozier and Frew (1990), doi:10.1109/36.58986 (sky view factor of a tilted surface).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import units
from forkairos.units import saturation_vapour_pressure

G0 = 9.80665       # m s-2
R_D = 287.05       # J kg-1 K-1
SIGMA = 5.670374e-8  # W m-2 K-4


# --------------------------------------------------------------------- temperature
def lapse_temperature(tas_s, z_s, z_t, gamma):
    """tas_t = tas_s - gamma * (z_t - z_s); gamma in K m-1, positive when cooling with height."""
    return tas_s - gamma * (z_t - z_s)


def local_lapse_rate(tas: xr.DataArray, orog: xr.DataArray, dims: tuple[str, ...],
                     bounds: tuple[float, float] = (-0.005, 0.0098)) -> xr.DataArray:
    """Lapse rate estimated from the product itself: least squares of tas on orog among
    the source cells, at each time step, clipped to ``bounds`` (K m-1)."""
    z = orog - orog.mean(dims)
    t = tas - tas.mean(dims)
    var = (z ** 2).sum(dims)
    if float(var) < 1.0:            # (almost) no altitude spread among the cells: no regression
        raise ValueError("lapse_rate='local' needs source cells of different altitudes")
    slope = (t * z).sum(dims) / var
    return (-slope).clip(*bounds)


def lapse_rate_from_levels(ta: xr.DataArray, zg: xr.DataArray, orog: xr.DataArray,
                           bounds: tuple[float, float] = (-0.005, 0.0098),
                           fallback: float = 0.0065) -> tuple[xr.DataArray, dict]:
    """Lapse rate of each cell and time step between the two lowest pressure levels
    **above the cell surface** (levels below it are extrapolated by ECMWF and skipped),
    clipped to ``bounds`` (K m-1, positive when cooling with height; the same bounds as
    :func:`local_lapse_rate`). Where fewer than two levels are above the surface,
    ``fallback``. Free-atmosphere gradient: no surface inversions.

    ``ta``, ``zg`` with dims (time, plev, lat, lon); returns (time, lat, lon) and counts."""
    ta = ta.transpose("time", "plev", ...)
    zg = zg.transpose("time", "plev", ...)
    order = np.argsort(-zg["plev"].values)              # high pressure first = lowest first
    t, z = ta.values[:, order], zg.values[:, order]
    above = z > orog.transpose(*ta.dims[2:]).values[None, None]
    k = np.argmax(above, axis=1)                         # first level above the surface
    ok = above.any(axis=1) & (k + 1 < z.shape[1])
    k1 = np.minimum(k + 1, z.shape[1] - 1)
    take = lambda a, i: np.take_along_axis(a, i[:, None], axis=1)[:, 0]
    with np.errstate(invalid="ignore", divide="ignore"):
        g = -(take(t, k1) - take(t, k)) / (take(z, k1) - take(z, k))
    raw = np.where(ok, g, fallback)
    out = np.clip(raw, *bounds)
    dims = ("time",) + ta.dims[2:]
    coords = {c: ta.coords[c] for c in ta.coords if set(ta.coords[c].dims) <= set(dims)}
    info = {"fallback_fraction": float((~ok).mean()),
            "clipped_fraction": float((ok & (raw != out)).mean()),
            "mean": float(out.mean()), "bounds": bounds, "fallback": fallback}
    return xr.DataArray(out, dims=dims, coords=coords), info


def interpolate_in_height(field: xr.DataArray, zg: xr.DataArray, z_t: xr.DataArray):
    """Value at altitude ``z_t`` from pressure levels, linear in height between the two
    levels that bracket it (the vertical interpolation of TopoSCALE, Fiddes and Gruber 2014).
    Returns the value and a boolean array marking the extrapolated values; see
    :func:`levels_at_height` for the details."""
    r = levels_at_height(field, zg, z_t)
    return r["value"], r["below"] | r["above"]


def levels_at_height(field: xr.DataArray, zg: xr.DataArray, z_t: xr.DataArray,
                     gradient_bounds: tuple[float, float] | None = None) -> dict:
    """Linear interpolation in height between pressure levels, with what was extrapolated.

    ``field`` and ``zg`` have dims ``(time, plev, *spatial)``; ``z_t`` has ``(*spatial)``.
    Outside the levels the two nearest levels are extrapolated linearly; with
    ``gradient_bounds`` (d field / dz) that extrapolation gradient is clipped (for
    temperature, the same bounds as the lapse rates). Returns ``value``, boolean
    ``below`` / ``above`` (target under the lowest or over the highest level) and
    ``distance`` (m beyond the nearest level; 0 inside).
    """
    order = np.argsort(-field["plev"].values)              # high pressure (low) first
    f = field.isel(plev=order).transpose("time", "plev", ...)
    z = zg.isel(plev=order).transpose("time", "plev", ...)
    fv, zv = f.values, z.values
    zt = np.broadcast_to(np.asarray(z_t.transpose(*f.dims[2:]).values)[None, None], (fv.shape[0], 1) + fv.shape[2:])
    n_lev = fv.shape[1]
    count = (zv <= zt).sum(axis=1, keepdims=True)
    k = np.clip(count - 1, 0, n_lev - 2)
    z0, z1 = np.take_along_axis(zv, k, 1), np.take_along_axis(zv, k + 1, 1)
    f0, f1 = np.take_along_axis(fv, k, 1), np.take_along_axis(fv, k + 1, 1)
    w = (zt - z0) / (z1 - z0)
    value = (f0 + w * (f1 - f0))[:, 0]
    below = (count == 0)[:, 0]
    above = (count == n_lev)[:, 0]
    zlow, zhigh = zv[:, :1], zv[:, -1:]
    distance = np.where(below, (zlow - zt)[:, 0], np.where(above, (zt - zhigh)[:, 0], 0.0))
    if gradient_bounds is not None and (below.any() or above.any()):
        g = np.clip((f1 - f0) / (z1 - z0), *gradient_bounds)[:, 0]
        edge_z = np.where(below, zlow[:, 0], zhigh[:, 0])
        edge_f = np.where(below, fv[:, 0], fv[:, -1])
        value = np.where(below | above, edge_f + g * (zt[:, 0] - edge_z), value)
    dims = ("time",) + f.dims[2:]
    coords = {c: f.coords[c] for c in f.coords if set(f.coords[c].dims) <= set(dims)}
    mk = lambda a: xr.DataArray(a, dims=dims, coords=coords)
    return {"value": mk(value), "below": mk(below), "above": mk(above), "distance": mk(distance)}


# extrapolation gradient of temperature from the levels, d T / dz (K m-1): the lapse-rate
# bounds (-0.005, 0.0098) with the sign of a derivative
TEMPERATURE_GRADIENT_BOUNDS = (-0.0098, 0.005)


def humidity_from_levels(hur: xr.DataArray, ta: xr.DataArray, zg: xr.DataArray, z_t: xr.DataArray,
                         tas_t: xr.DataArray) -> tuple[xr.DataArray, dict]:
    """Relative humidity (over water, %) at ``z_t``: the vapour pressure of each level
    (``hur`` over water times the saturation at the level temperature) is interpolated in
    height as its logarithm (vapour pressure falls about exponentially with height), then
    divided by the saturation at the target temperature ``tas_t``. Interpolating the
    vapour pressure, not the relative humidity, keeps the result consistent with the target
    temperature whatever saturation convention the product used (the adapters give ``hur``
    over water). Clipped to 0-100 %."""
    e = (hur.clip(min=1e-3) / 100.0) * saturation_vapour_pressure(ta)
    r = levels_at_height(np.log(e), zg, z_t)
    rh = (100.0 * np.exp(r["value"]) / saturation_vapour_pressure(tas_t)).clip(0.0, 100.0)
    return rh, r


# --------------------------------------------------------------------- pressure
def pressure_hypsometric(ps_s, tas_s, tas_t, z_s, z_t):
    """Hypsometric equation with the mean of the two temperatures."""
    t_mean = 0.5 * (tas_s + tas_t)
    return ps_s * np.exp(-G0 * (z_t - z_s) / (R_D * t_mean))


def pressure_standard_atmosphere(z_t):
    """ICAO standard atmosphere (troposphere), in Pa."""
    return 101325.0 * (1.0 - 2.25577e-5 * z_t) ** 5.25588


# --------------------------------------------------------------------- humidity
def humidity_constant_q(hurs_s, tas_s, ps_s, tas_t, ps_t):
    """Relative humidity at the target keeping specific humidity constant.

    Vapour pressure scales with total pressure (e_t = e_s * p_t / p_s); capped at 100 %.
    """
    e_s = hurs_s / 100.0 * saturation_vapour_pressure(tas_s)
    e_t = e_s * ps_t / ps_s
    return (100.0 * e_t / saturation_vapour_pressure(tas_t)).clip(0.0, 100.0)


# --------------------------------------------------------------------- shortwave
def diffuse_fraction_erbs(kt):
    kt = np.clip(kt, 0.0, 1.0)
    mid = 0.9511 - 0.1604 * kt + 4.388 * kt ** 2 - 16.638 * kt ** 3 + 12.336 * kt ** 4
    return xr.where(kt <= 0.22, 1.0 - 0.09 * kt, xr.where(kt <= 0.80, mid, 0.165))


def shortwave_terrain(rsds_s, toa, zenith, azimuth, slope, aspect, horizon_at_sun, svf,
                      min_sun_elevation=np.radians(2.0), max_ratio=5.0):
    """Shortwave on the tilted, shaded target surface from horizontal shortwave, with the
    sun position of one instant (kept for single-instant use; :func:`downscale` uses
    :func:`shortwave_terrain_interval`, which integrates the geometry over the interval).

    1. Clearness index kt = rsds / TOA; diffuse fraction from Erbs et al. (1982).
    2. Direct beam: scaled by cos(incidence)/cos(zenith), zero when the sun is
       below the local horizon; all diffuse when the sun is below
       ``min_sun_elevation`` (the ratio is unstable there).
    3. Diffuse: isotropic, scaled by the sky view factor of the tilted surface.
       Terrain-reflected radiation is neglected (stated approximation).
    """
    kt = xr.where(toa > 1.0, rsds_s / toa.where(toa > 1.0), 0.0)
    fd = diffuse_fraction_erbs(kt)
    sun_elev = np.pi / 2 - zenith
    low_sun = sun_elev < min_sun_elevation
    fd = xr.where(low_sun, 1.0, fd)
    diffuse_h = fd * rsds_s
    direct_h = rsds_s - diffuse_h

    cos_z = np.cos(zenith)
    cos_i = np.cos(slope) * cos_z + np.sin(slope) * np.sin(zenith) * np.cos(azimuth - aspect)
    ratio = xr.where(low_sun, 0.0, (np.maximum(cos_i, 0.0) / cos_z.where(~low_sun)).clip(0.0, max_ratio))
    lit = sun_elev > horizon_at_sun
    return direct_h * ratio * lit + diffuse_h * svf


def shortwave_terrain_interval(rsds_s, toa, beam, low_share, svf, max_ratio=5.0):
    """Shortwave on the tilted, shaded target surface, with the geometry integrated over
    the interval (:func:`interval_beam_factor`).

    ``rsds_s`` and ``toa`` are interval means on a horizontal plane. The direct part
    ``(1 - f_d) rsds`` is spread over the sub-intervals in proportion to cos(zenith)
    (constant beam over the interval); on the slope it becomes ``beam`` times that, where
    ``beam`` = sum over sub-intervals of max(cos i, 0) * lit / sum of cos(zenith), both over
    the sub-intervals with the sun above ``min_sun_elevation``. The share of the beam in
    the low-sun sub-intervals (``low_share``) is treated as diffuse. ``beam`` is capped at
    ``max_ratio``. Returns the shortwave and the fraction of values where the cap acted.
    """
    kt = xr.where(toa > 1.0, rsds_s / toa.where(toa > 1.0), 0.0)
    fd = diffuse_fraction_erbs(kt)
    direct_h = (1.0 - fd) * rsds_s * (1.0 - low_share)
    diffuse_h = rsds_s - direct_h
    capped = (beam > max_ratio) & (direct_h > 0)
    out = direct_h * beam.clip(0.0, max_ratio) + diffuse_h * svf
    return out, float(capped.mean())


def interval_beam_factor(time_end, lat, lon, step_s, slope, aspect, horizon, n_sub=6,
                         min_sun_elevation=np.radians(2.0)):
    """Sun-weighted mean of the direct-beam factor over each interval ending at ``time_end``.

    For sub-intervals k (``n_sub`` per step, at their midpoints): cos z_k, cos i_k on the
    slope and lit_k (sun above the local horizon). Returns ``beam`` = sum_k max(cos i_k, 0)
    lit_k / sum_k cos z_k and ``low_share`` = share of sum_k cos z_k in sub-intervals with
    the sun below ``min_sun_elevation`` (both over sub-intervals with the sun up), shaped
    (time, *spatial) like ``slope``. Evaluating incidence and shading in each sub-interval,
    not at the interval midpoint, matters for 3-hourly forcing in deep valleys.
    """
    from forkairos.scaling import solar
    time_end = pd.DatetimeIndex(time_end)
    sdims = slope.dims
    shape = slope.shape
    lat_f, lon_f = np.asarray(lat).ravel(), np.asarray(lon).ravel()
    num = np.zeros((len(time_end),) + shape)
    den = np.zeros_like(num)
    low = np.zeros_like(num)
    offsets = (np.arange(n_sub) + 0.5) / n_sub * step_s - step_s
    sl, asp = slope.values[None], aspect.values[None]
    for off in offsets:
        zen, az = solar.position(time_end + pd.to_timedelta(off, unit="s"), lat_f, lon_f)
        zen = zen.reshape((len(time_end),) + shape)
        az = az.reshape((len(time_end),) + shape)
        cz = np.maximum(np.cos(zen), 0.0)
        elev = np.pi / 2 - zen
        high = elev >= min_sun_elevation
        h_sun = horizon_toward(horizon, xr.DataArray(az, dims=("time",) + sdims)).values
        cos_i = np.cos(sl) * np.cos(zen) + np.sin(sl) * np.sin(zen) * np.cos(az - asp)
        num += np.where(high & (elev > h_sun), np.maximum(cos_i, 0.0), 0.0)
        den += np.where(high, cz, 0.0)
        low += np.where(high, 0.0, cz)
    tot = den + low
    with np.errstate(invalid="ignore", divide="ignore"):
        beam = np.where(den > 0, num / den, 0.0)
        low_share = np.where(tot > 0, low / tot, 1.0)
    mk = lambda a: xr.DataArray(a, dims=("time",) + sdims, coords={"time": time_end})
    return mk(beam), mk(low_share)


def horizon_toward(horizon: xr.DataArray, azimuth_sun: xr.DataArray) -> xr.DataArray:
    """Horizon angle in the direction of the sun, linear between the traced azimuths.

    ``horizon`` has dims ``(azimuth, *spatial)``; ``azimuth_sun`` has ``(time, *spatial)``.
    """
    spatial = [d for d in horizon.dims if d != "azimuth"]
    sun = azimuth_sun.transpose("time", *spatial)
    n = horizon.sizes["azimuth"]
    pos = (sun.values % (2 * np.pi)) / (2 * np.pi / n)
    i0 = np.floor(pos).astype(int) % n
    w = pos - np.floor(pos)
    h = np.broadcast_to(horizon.transpose("azimuth", *spatial).values[None],
                        (pos.shape[0], n) + pos.shape[1:])
    v0 = np.take_along_axis(h, i0[:, None], axis=1)[:, 0]
    v1 = np.take_along_axis(h, ((i0 + 1) % n)[:, None], axis=1)[:, 0]
    return sun.copy(data=(1 - w) * v0 + w * v1)


# --------------------------------------------------------------------- longwave
# Clear-sky emissivity eps = a + b (e/T)^(1/m), e in Pa, T in K (Konzelmann et al. 1994 form)
EMISSIVITY = {
    # Greenland ice sheet; doi:10.1016/0921-8181(94)90013-2
    "konzelmann": (0.23, 0.484, 8.0),
    # recalibrated on Swiss Alpine stations; doi:10.5194/acp-12-5077-2012. Used by TopoSCALE
    # (Fiddes and Gruber 2014, eq. 1) and TopoPyScale (toposcale_core.LW_X1, LW_X2, e in Pa)
    "gubler": (0.23, 0.43, 5.7),
}


def clear_sky_emissivity(tas, hurs, constants: str | tuple = "konzelmann"):
    """a + b (e/T)^(1/m) with e in Pa, T in K; ``constants`` names a set of :data:`EMISSIVITY`."""
    a, b, m = EMISSIVITY[constants] if isinstance(constants, str) else constants
    e = hurs / 100.0 * saturation_vapour_pressure(tas)
    return a + b * (e / tas) ** (1.0 / m)


def longwave_elevation(rlds_s, tas_s, hurs_s, tas_t, hurs_t, svf=1.0, constants="konzelmann",
                       info: dict | None = None):
    """TopoSCALE-style: keep the cloud part of the emissivity, recompute the clear-sky
    part and the temperature at the target; sky view factor with terrain emitting as
    a black body at air temperature (an assumption: snow-covered or sun-heated terrain
    is not at air temperature).

    The effective emissivity (relative to the local air temperature) is clipped to
    0-1. It can exceed 1 with a temperature inversion (warmer air above); the clip then
    removes longwave, and ``info["emissivity_clipped_fraction"]`` records how often."""
    eps_all_s = rlds_s / (SIGMA * tas_s ** 4)
    d_cloud = eps_all_s - clear_sky_emissivity(tas_s, hurs_s, constants)
    raw = clear_sky_emissivity(tas_t, hurs_t, constants) + d_cloud
    if info is not None:
        info["emissivity_clipped_fraction"] = float(((raw > 1.0) | (raw < 0.0)).mean())
        info["negative_cloud_term_fraction"] = float((d_cloud < 0).mean())
        info["effective_emissivity_min"] = float(raw.clip(0.0, 1.0).min())
    eps_t = raw.clip(0.0, 1.0)
    sky = eps_t * SIGMA * tas_t ** 4
    return svf * sky + (1.0 - svf) * SIGMA * tas_t ** 4


def longwave_sky_view(rlds_s, tas, svf):
    """The sky view term of :func:`longwave_elevation` alone (no altitude change): the visible
    sky gives the product's longwave, the visible terrain emits as a black body at air
    temperature (same assumption)."""
    return svf * rlds_s + (1.0 - svf) * SIGMA * tas ** 4


def cloud_fraction_crawford_duchon(rsds: xr.DataArray, toa: xr.DataArray, z: xr.DataArray,
                                   min_toa_daily: float = 20.0) -> xr.DataArray:
    """Daily cloud fraction 1 - S/S_clear, S_clear = (0.75 + 2e-5 z) * TOA (FAO-56),
    applied to every step of the day. Days with almost no sun get the neighbours' value.

    An adaptation of Crawford and Duchon (1999), who estimate the cloud fraction
    continuously during the day from the solar ratio: here the ratio is of daily means,
    the clear-sky reference is FAO-56 and the clear-sky emissivity is chosen apart
    (Konzelmann or Gubler). ``z`` must be the altitude the shortwave refers to (the
    product cell, for the interpolated product shortwave), so altitude is not read as
    cloud. Days are those of the interval **starts** (a flux stamped D+1 00:00 belongs
    to day D)."""
    t = pd.DatetimeIndex(rsds["time"].values)
    step = t[1] - t[0] if len(t) > 1 else pd.Timedelta(hours=1)
    day = xr.DataArray((t - step).floor("D"), dims="time", coords={"time": rsds["time"]})
    s = rsds.groupby(day.rename("day")).mean()
    s0 = toa.groupby(day.rename("day")).mean() * (0.75 + 2e-5 * z)
    c = (1.0 - s / s0).where(s0 > min_toa_daily * 0.75).clip(0.0, 1.0)
    c = units.fill_forward_backward(c.interpolate_na("day"), "day")
    return c.sel(day=day).drop_vars("day")


def longwave_parameterized(tas_t, hurs_t, cloud, svf=1.0, constants="konzelmann"):
    """All-sky longwave, Crawford and Duchon (1999): eps = c + (1 - c) eps_clear."""
    eps = cloud + (1.0 - cloud) * clear_sky_emissivity(tas_t, hurs_t, constants)
    return svf * eps * SIGMA * tas_t ** 4 + (1.0 - svf) * SIGMA * tas_t ** 4


# --------------------------------------------------------------------- precipitation
def sky_view_factor(horizon, slope, aspect, azimuths):
    """Sky view factor of the tilted surface (isotropic sky), Dozier and Frew (1990):

    V = 1/(2 pi) integral [cos b sin^2 H + sin b cos(phi - a) (H - sin H cos H)] dphi,

    with H the horizon zenith angle in direction phi, limited by the plane itself:
    H = min(pi/2 - h, atan2(cos b, -sin b cos(phi - a))). Gives 1 on open flat ground,
    (1 + cos b)/2 on an open slope, and mean cos^2 h on flat ground with horizon h.
    ``horizon`` (n_az, ...) elevation angles; ``slope``, ``aspect`` (...) radians."""
    az = np.asarray(azimuths).reshape((-1,) + (1,) * np.ndim(slope))
    c = np.cos(az - aspect)
    h_self = np.arctan2(np.cos(slope), -np.sin(slope) * c)
    H = np.minimum(np.pi / 2 - horizon, h_self)
    f = np.cos(slope) * np.sin(H) ** 2 + np.sin(slope) * c * (H - np.sin(H) * np.cos(H))
    return np.clip(f.mean(axis=0), 0.0, 1.0)


def precipitation_factor(z_s, z_t, fraction_per_100m, bounds=(0.5, 1.5)):
    """Multiplicative factor 1 + f * (z_t - z_s)/100, clipped to ``bounds`` (as CHM p_lapse)."""
    return (1.0 + fraction_per_100m * (z_t - z_s) / 100.0).clip(*bounds)
