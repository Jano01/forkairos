"""Physical scaling methods, one per variable. All inputs and outputs in canonical units.

``*_s`` = value of the source field interpolated to the target (at the source
cell altitude ``z_s``); ``*_t`` = value at the target altitude ``z_t``.

References (DOIs to verify before citing, as the projects require):
- Erbs, Klein and Duffie (1982), Solar Energy 28, 293-302 (diffuse fraction).
- Konzelmann et al. (1994), Global and Planetary Change 9, 143-164 (clear-sky emissivity).
- Fiddes and Gruber (2014), GMD 7, 387-405, doi:10.5194/gmd-7-387-2014 (TopoSCALE:
  longwave scaled through the clear-sky emissivity, cloud term kept).
- Crawford and Duchon (1999), J. Appl. Meteor. 38, 474-480 (cloud fraction from solar ratio).
- Allen et al. (1998), FAO-56, eq. 37 (clear-sky shortwave, 0.75 + 2e-5 z).
"""
from __future__ import annotations

import numpy as np
import xarray as xr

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
    slope = (t * z).sum(dims) / (z ** 2).sum(dims)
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
    """TopoSCALE (Fiddes and Gruber 2014): value at altitude ``z_t`` from pressure levels,
    linear in height between the two levels that bracket it.

    ``field`` and ``zg`` have dims ``(time, plev, *spatial)``; ``z_t`` has ``(*spatial)``.
    Outside the levels the two nearest levels are extrapolated linearly; the
    returned boolean array marks those values.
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
    outside = ((count == 0) | (count == n_lev))[:, 0]
    dims = ("time",) + f.dims[2:]
    coords = {c: f.coords[c] for c in f.coords if set(f.coords[c].dims) <= set(dims)}
    return xr.DataArray(value, dims=dims, coords=coords), xr.DataArray(outside, dims=dims, coords=coords)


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
    """Shortwave on the tilted, shaded target surface from horizontal shortwave.

    1. Clearness index kt = rsds / TOA; diffuse fraction from Erbs et al. (1982).
    2. Direct beam: scaled by cos(incidence)/cos(zenith), zero when the sun is
       below the local horizon; all diffuse when the sun is below
       ``min_sun_elevation`` (the ratio is unstable there).
    3. Diffuse: isotropic, scaled by the sky view factor. Terrain-reflected
       radiation is neglected (stated approximation).

    ``zenith``/``azimuth`` at the interval midpoint; ``horizon_at_sun`` is the
    horizon angle in the sun's direction.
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


def longwave_elevation(rlds_s, tas_s, hurs_s, tas_t, hurs_t, svf=1.0, constants="konzelmann"):
    """TopoSCALE-style: keep the cloud part of the emissivity, recompute the clear-sky
    part and the temperature at the target; sky view factor with terrain emitting as
    a black body at air temperature."""
    eps_all_s = rlds_s / (SIGMA * tas_s ** 4)
    d_cloud = eps_all_s - clear_sky_emissivity(tas_s, hurs_s, constants)
    eps_t = (clear_sky_emissivity(tas_t, hurs_t, constants) + d_cloud).clip(0.0, 1.0)
    sky = eps_t * SIGMA * tas_t ** 4
    return svf * sky + (1.0 - svf) * SIGMA * tas_t ** 4


def cloud_fraction_crawford_duchon(rsds: xr.DataArray, toa: xr.DataArray, z: xr.DataArray,
                                   min_toa_daily: float = 20.0) -> xr.DataArray:
    """Daily cloud fraction 1 - S/S_clear, S_clear = (0.75 + 2e-5 z) * TOA (FAO-56),
    applied to every hour of the day. Days with almost no sun get the neighbours' value."""
    s = rsds.resample(time="1D").mean()
    s0 = toa.resample(time="1D").mean() * (0.75 + 2e-5 * z)
    c = (1.0 - s / s0).where(s0 > min_toa_daily * 0.75).clip(0.0, 1.0)
    c = c.interpolate_na("time").ffill("time").bfill("time")
    return c.reindex(time=rsds["time"], method="ffill").bfill("time")


def longwave_parameterized(tas_t, hurs_t, cloud, svf=1.0, constants="konzelmann"):
    """All-sky longwave, Crawford and Duchon (1999): eps = c + (1 - c) eps_clear."""
    eps = cloud + (1.0 - cloud) * clear_sky_emissivity(tas_t, hurs_t, constants)
    return svf * eps * SIGMA * tas_t ** 4 + (1.0 - svf) * SIGMA * tas_t ** 4


# --------------------------------------------------------------------- precipitation
def precipitation_factor(z_s, z_t, fraction_per_100m, bounds=(0.5, 1.5)):
    """Multiplicative factor 1 + f * (z_t - z_s)/100, clipped to ``bounds`` (as CHM p_lapse)."""
    return (1.0 + fraction_per_100m * (z_t - z_s) / 100.0).clip(*bounds)
