"""Scaling from the product grid to a target, only where it is needed and possible.

For each variable, :func:`plan` answers two questions and records the answer
(:class:`~forkairos.provenance.ScalingDecision`):

**Is it needed?** Not when the target model scales by itself (CHM), when the
product is already about as fine as the target (``ratio_min``), when the
target barely differs in altitude from the product cells (``relief_min_m``,
on the 90th percentile of |z_target - z_source|), or when there is no reliable
terrain dependence (precipitation by default, SnowDA7 H-29; wind without a
wind model).

**Is it possible?** It depends on the inputs: pressure levels (TopoSCALE,
Fiddes and Gruber 2014), a product lapse rate or a fixed one for temperature; terrain (slope, aspect, horizon, sky view) for
shortwave; the product's longwave, or an explicit parameterization when the
product has none (a decision the user takes: SPTC M2a-2).

:func:`downscale` then applies the plan. Variables that need nothing are
interpolated horizontally (bilinear; nearest at the edges).
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import schema
from forkairos.provenance import Provenance, ScalingDecision
from forkairos.scaling import methods, remap, solar
from forkairos.scaling.target import Target
from forkairos.units import dewpoint_from_relative_humidity, wind_speed_direction
from forkairos.vocabulary import PRESSURE_LEVEL

__all__ = ["ScalingOptions", "Target", "plan", "downscale", "diagnostics"]

MODELS_THAT_SCALE = {"chm": "CHM interpolates the forcing and applies its own lapse rates, "
                            "terrain radiation and wind model"}


@dataclass
class ScalingOptions:
    model: str = "generic"                  # "generic", "fsm2"; "chm" -> nothing is scaled
    ratio_min: float = 2.0                  # source spacing / target spacing below which only interpolate
    relief_min_m: float = 50.0              # p90 |z_t - z_s| below which altitude corrections are skipped
    slope_min_deg: float = 5.0              # median slope below which shortwave terrain correction is skipped
    lapse_rate: str | float = "auto"        # "auto" (pressure levels > product > fixed), "pressure_levels",
                                            # "product", "local", or K/m
    fixed_lapse_rate: float = 0.0065        # K m-1, used by "auto" when the product gives none
    precipitation_gradient: float | None = None   # fraction per 100 m; None = no gradient (default)
    precipitation_remap: str = "bilinear"   # or "conservative", "bilinear_conserving" (see scaling.remap)
    rlds_parameterization: str | None = None      # None = error if the product has no rlds; "crawford_duchon"
    clear_sky_emissivity: str = "konzelmann"      # or "gubler" (TopoSCALE/TopoPyScale); see methods.EMISSIVITY
    chunk_days: int = 31


# ----------------------------------------------------------------------------- diagnostics
def _to_target(da: xr.DataArray, target: Target) -> xr.DataArray:
    """Bilinear interpolation of a (time,) lat, lon field to the target points; nearest at edges."""
    tlat, tlon = target.ds["lat"], target.ds["lon"]
    lat = xr.DataArray(tlat.values, dims=tlat.dims)
    lon = xr.DataArray(tlon.values, dims=tlon.dims)
    out = da.interp(lat=lat, lon=lon, method="linear")
    if bool(out.isnull().any()):
        nearest = da.sel(lat=lat, lon=lon, method="nearest").drop_vars(["lat", "lon"], errors="ignore")
        out = out.drop_vars(["lat", "lon"], errors="ignore").fillna(nearest)
    out = out.drop_vars(["lat", "lon"], errors="ignore")
    order = (("time",) if "time" in out.dims else ()) + tuple(d for d in out.dims if d != "time")
    return out.transpose(*order)


def diagnostics(src: xr.Dataset, target: Target) -> dict:
    """The numbers the 'needed' rules use."""
    lat, lon = src["lat"].values, src["lon"].values
    mid = np.radians(float(np.mean(lat)))
    dy = float(np.median(np.diff(lat))) * 111_195 if lat.size > 1 else np.nan
    dx = float(np.median(np.diff(lon))) * 111_195 * np.cos(mid) if lon.size > 1 else np.nan
    src_m = float(np.sqrt(abs(dx * dy)))
    tgt_m = target.spacing_m
    z_s = _to_target(src["orog"], target)
    dz = np.abs(target.ds["elevation"].values - z_s.values)
    out = {
        "source_spacing_m": round(src_m, 1),
        "target_spacing_m": tgt_m,
        "spacing_ratio": round(src_m / tgt_m, 2) if tgt_m else float("inf"),
        "dz_median_m": round(float(np.median(dz)), 1),
        "dz_p90_m": round(float(np.percentile(dz, 90)), 1),
        "dz_max_m": round(float(dz.max()), 1),
    }
    if target.has_terrain:
        out["slope_median_deg"] = round(float(np.degrees(np.median(target.ds["slope"]))), 1)
        out["horizon_max_deg"] = round(float(np.degrees(target.ds["horizon"].max())), 1)
    return out


# ----------------------------------------------------------------------------- plan
def plan(src: xr.Dataset, target: Target, opts: ScalingOptions | None = None) -> tuple[list[ScalingDecision], dict]:
    opts = opts or ScalingOptions()
    diag = diagnostics(src, target)
    present = set(src.data_vars) - {"orog", "tas_lapse_rate", *PRESSURE_LEVEL}
    decisions: list[ScalingDecision] = []

    def add(var, method, reason, **params):
        decisions.append(ScalingDecision(var, method, reason, params))

    if opts.model.lower() in MODELS_THAT_SCALE:
        for v in sorted(present):
            add(v, "none", f"not needed: {MODELS_THAT_SCALE[opts.model.lower()]}")
        return decisions, diag

    fine = diag["spacing_ratio"] >= opts.ratio_min
    relief = fine and diag["dz_p90_m"] >= opts.relief_min_m
    why_flat = (f"not needed: product spacing only {diag['spacing_ratio']} x the target"
                if not fine else
                f"not needed: p90 |dz| = {diag['dz_p90_m']} m < {opts.relief_min_m} m")

    # temperature
    if "tas" in present:
        if relief:
            gamma, why = _lapse_choice(src, opts)
            if gamma == "pressure_levels":
                add("tas", "pressure_levels", f"needed: p90 |dz| = {diag['dz_p90_m']} m; {why}",
                    levels_hPa=[float(p) / 100 for p in src["plev"].values])
            else:
                add("tas", "lapse_rate", f"needed: p90 |dz| = {diag['dz_p90_m']} m; {why}", lapse_rate=gamma)
        else:
            add("tas", "interpolation", why_flat)
    # pressure
    if "ps" in present:
        if relief:
            add("ps", "hypsometric", "needed: follows the altitude difference; possible: tas and ps available")
        else:
            add("ps", "interpolation", why_flat)
    else:
        add("ps", "standard_atmosphere", "not in the product: computed from target altitude (ICAO)")
    # humidity
    if "hurs" in present:
        if relief and "hur" in src and "zg" in src and \
                any(d.method == "pressure_levels" for d in decisions):
            add("hurs", "pressure_levels", "needed: relative humidity changes with altitude; "
                                           "taken from the pressure levels at the target altitude")
        elif relief:
            add("hurs", "constant_specific_humidity",
                "needed: relative humidity changes with temperature; specific humidity kept")
        else:
            add("hurs", "interpolation", why_flat)
    if "tdps" in present or "hurs" in present:
        add("tdps", "derived", "recomputed at the target from tas and hurs")
    # shortwave
    if "rsds" in present:
        if not fine:
            add("rsds", "interpolation", why_flat)
        elif not target.has_terrain:
            add("rsds", "interpolation", "not possible: the target has no slope, aspect or horizon")
        elif diag.get("slope_median_deg", 0) < opts.slope_min_deg and diag.get("horizon_max_deg", 0) < opts.slope_min_deg:
            add("rsds", "interpolation", f"not needed: median slope {diag['slope_median_deg']} deg "
                                         f"and horizons below {opts.slope_min_deg} deg")
        else:
            add("rsds", "terrain", f"needed: median slope {diag['slope_median_deg']} deg, "
                                   f"horizons up to {diag['horizon_max_deg']} deg; "
                                   "Erbs diffuse split, incidence angle, horizon shading, sky view factor")
    # longwave
    svf_note = " and sky view factor" if target.has_terrain else ""
    if opts.clear_sky_emissivity not in methods.EMISSIVITY:
        raise ValueError(f"clear_sky_emissivity must be one of {sorted(methods.EMISSIVITY)}")
    eps_params = {"clear_sky_emissivity": opts.clear_sky_emissivity,
                  "a_b_m": list(methods.EMISSIVITY[opts.clear_sky_emissivity])}
    if "rlds" in present:
        if relief:
            add("rlds", "elevation_emissivity",
                f"needed: altitude changes T and humidity; clear-sky emissivity recomputed{svf_note}, cloud part kept",
                **eps_params)
        else:
            add("rlds", "interpolation", why_flat)
    elif opts.rlds_parameterization == "crawford_duchon":
        if not {"rsds", "tas", "hurs"} <= present:
            raise ValueError("rlds parameterization needs rsds, tas and hurs in the product")
        add("rlds", "crawford_duchon",
            f"not in the product: daily cloud fraction from the solar ratio, clear sky "
            f"({opts.clear_sky_emissivity}){svf_note} (parameterization chosen by the user)", **eps_params)
    else:
        add("rlds", "missing", "not in the product and no parameterization chosen: set "
                                "ScalingOptions.rlds_parameterization (decision SPTC M2a-2)")
    # precipitation
    for v in ("pr", "prsn"):
        if v in present:
            remap, why_remap = _remap_choice(src, target, opts)
            if opts.precipitation_gradient is not None and relief:
                add(v, "gradient", f"chosen by the user; {why_remap}",
                    fraction_per_100m=opts.precipitation_gradient, remap=remap)
            else:
                add(v, "interpolation", f"no reliable altitude dependence by default (SnowDA7 H-29); {why_remap}",
                    remap=remap)
    # wind and clouds
    for v in ("sfcWind", "sfcWindDir", "uas", "vas"):
        if v in present:
            add(v, "interpolation", "not possible without a wind model (WindNinja/WindMapper)")
    if "clt" in present:
        add("clt", "interpolation", "no altitude dependence assumed")
    return decisions, diag


def _remap_choice(src: xr.Dataset, target: Target, opts: ScalingOptions) -> tuple[str, str]:
    choice = opts.precipitation_remap
    if choice not in remap.METHODS:
        raise ValueError(f"precipitation_remap must be one of {remap.METHODS}")
    if choice == "bilinear":
        return "bilinear", ("bilinear horizontal interpolation (smooth; does not conserve mass exactly, "
                            "the ratio is recorded when the target is a grid)")
    if target.kind != "grid":
        return "bilinear", "bilinear to the points: mass conservation needs target cells with an area"
    if not {"lat", "lon"} <= set(src.dims) or src.sizes["lat"] < 2 or src.sizes["lon"] < 2:
        return "bilinear", "bilinear: mass-conserving remap needs a regular lat/lon source of at least 2 x 2 cells"
    if choice == "conservative":
        return "conservative", "area-weighted remap from the source cells (conserves mass; piecewise constant)"
    return "bilinear_conserving", ("bilinear rescaled per source cell so each cell keeps its mean "
                                   "(conserves mass over the target)")


def _lapse_choice(src: xr.Dataset, opts: ScalingOptions) -> tuple[str | float, str]:
    choice = opts.lapse_rate
    has_levels = "ta" in src and "zg" in src and src.sizes.get("plev", 0) >= 2
    if choice == "auto":
        choice = "pressure_levels" if has_levels else \
            "product" if "tas_lapse_rate" in src else float(opts.fixed_lapse_rate)
    if choice == "pressure_levels":
        if not has_levels:
            raise ValueError("lapse_rate='pressure_levels' needs ta and zg on at least two levels")
        return "pressure_levels", ("possible: free-atmosphere temperature from pressure levels at the target "
                                   "altitude (TopoSCALE); misses surface inversions and the boundary layer")
    if choice == "product":
        if "tas_lapse_rate" not in src:
            raise ValueError("lapse_rate='product' but the product gives no tas_lapse_rate")
        lr = src["tas_lapse_rate"]
        const = float(lr.max() - lr.min()) < 1e-9
        detail = f"constant {float(lr.mean()):.4f} K/m" if const else "variable"
        return "product", f"possible: lapse rate given by the product ({detail})"
    if choice == "local":
        return "local", "possible: lapse rate regressed on the product cells at each step, clipped"
    return float(choice), f"possible: fixed lapse rate {float(choice):.4f} K/m"


# ----------------------------------------------------------------------------- apply
def downscale(src: xr.Dataset, target: Target, opts: ScalingOptions | None = None,
              provenance: Provenance | None = None) -> tuple[xr.Dataset, Provenance]:
    """Scale an intermediate dataset to ``target`` following :func:`plan`."""
    opts = opts or ScalingOptions()
    decisions, diag = plan(src, target, opts)
    missing = [d for d in decisions if d.method == "missing"]
    if missing:
        raise ValueError("; ".join(f"{d.variable}: {d.reason}" for d in missing))
    prov = provenance or Provenance(product=src.attrs.get("product", "unknown"))
    prov.scaling = decisions
    prov.config = {**prov.config, "scaling_options": asdict(opts), "scaling_diagnostics": diag,
                   "target": {"kind": target.kind, "crs": target.crs, **target.ds.attrs}}

    if opts.model.lower() in MODELS_THAT_SCALE:
        return src, prov

    how = {d.variable: d for d in decisions}
    times = pd.DatetimeIndex(src["time"].values)
    day_index = (times - times[0]).days // opts.chunk_days
    how["_n_time"] = len(times)
    precip = [v for v in ("pr", "prsn") if v in how and how[v].method != "none"]
    if precip and target.kind == "grid":
        try:
            how["_overlap"] = remap.overlap(src, target)
        except ValueError:           # source not a regular lat/lon grid of 2 x 2 cells or more
            if any(how[v].parameters.get("remap") != "bilinear" for v in precip):
                raise
        if "_overlap" in how:
            cov = how["_overlap"].covered
            for v in precip:
                how[v].parameters["target_cells_partly_outside_source"] = int((cov < 1 - 1e-6).sum())
                how[v].parameters["_mass"] = [0.0, 0.0]
    parts = [_apply(src.isel(time=np.where(day_index == k)[0]), target, how, opts)
             for k in np.unique(day_index)]
    out = xr.concat(parts, dim="time")
    for d in decisions:
        m = d.parameters.pop("_mass", None)
        if m is not None and m[1] > 0:
            d.parameters["mass_ratio"] = round(m[0] / m[1], 6)   # target / source, before any gradient

    out = out.assign_coords({c: target.ds[c] for c in target.ds.coords if c != "azimuth"})
    out["orog"] = target.ds["elevation"]
    attrs = {k: v for k, v in src.attrs.items() if k not in ("Conventions", "forkairos_format", "product")}
    out = schema.finalize(out, product=src.attrs.get("product", "unknown"), **attrs,
                          scaled_to=f"{target.kind} {target.crs} {target.ds.attrs.get('resolution_m', '')}".strip(),
                          crs=str(target.crs))
    if "x" in out.coords:
        out["x"].attrs = target.ds["x"].attrs
        out["y"].attrs = target.ds["y"].attrs
    return out, prov


def _apply(src: xr.Dataset, target: Target, how: dict, opts: ScalingOptions) -> xr.Dataset:
    t = target.ds
    sdims = target.spatial_dims
    z_t = t["elevation"]
    z_s = _to_target(src["orog"], target)
    dz = z_t - z_s
    out = xr.Dataset()
    interp = {v: _to_target(src[v], target) for v in src.data_vars if v not in ("orog",)}
    if "tas" in how and how["tas"].method == "pressure_levels":
        ta_t, outside = methods.interpolate_in_height(interp["ta"], interp["zg"], z_t)
        how["tas"].parameters["extrapolated_fraction"] = round(
            how["tas"].parameters.get("extrapolated_fraction", 0.0) + float(outside.sum()) / (how["_n_time"] * z_t.size), 6)

    # temperature
    if "tas" in interp:
        d = how["tas"]
        if d.method == "lapse_rate":
            gamma = d.parameters["lapse_rate"]
            if gamma == "product":
                g = interp["tas_lapse_rate"]
            elif gamma == "local":
                g = methods.local_lapse_rate(src["tas"], src["orog"], ("lat", "lon"))
            else:
                g = float(gamma)
            out["tas"] = methods.lapse_temperature(interp["tas"], z_s, z_t, g)
        elif d.method == "pressure_levels":
            out["tas"] = ta_t
        else:
            out["tas"] = interp["tas"]
    # pressure
    d = how["ps"]
    if d.method == "hypsometric":
        out["ps"] = methods.pressure_hypsometric(interp["ps"], interp["tas"], out["tas"], z_s, z_t)
    elif d.method == "standard_atmosphere":
        out["ps"] = methods.pressure_standard_atmosphere(z_t).broadcast_like(out["tas"]) \
            if "tas" in out else methods.pressure_standard_atmosphere(z_t)
    else:
        out["ps"] = interp["ps"]
    # humidity
    if "hurs" in interp:
        if how["hurs"].method == "pressure_levels":
            out["hurs"] = methods.interpolate_in_height(interp["hur"], interp["zg"], z_t)[0].clip(0.0, 100.0)
        elif how["hurs"].method == "constant_specific_humidity":
            ps_s = interp["ps"] if "ps" in interp else methods.pressure_standard_atmosphere(z_s)
            out["hurs"] = methods.humidity_constant_q(interp["hurs"], interp["tas"], ps_s, out["tas"], out["ps"])
        else:
            out["hurs"] = interp["hurs"]
        out["tdps"] = dewpoint_from_relative_humidity(out["tas"], out["hurs"])

    # solar geometry, only if a radiation method needs it
    needs_sun = how.get("rsds") and how["rsds"].method == "terrain" or \
        how.get("rlds") and how["rlds"].method == "crawford_duchon"
    if needs_sun:
        times = pd.DatetimeIndex(src["time"].values)
        step = float((times[1] - times[0]).total_seconds()) if len(times) > 1 else 3600.0
        shape = tuple(t.sizes[dm] for dm in sdims)
        cosz, zen, az = solar.interval_mean_position(times, t["lat"].values.ravel(), t["lon"].values.ravel(), step)
        mk = lambda a: xr.DataArray(a.reshape((len(times),) + shape), dims=("time",) + sdims,
                                    coords={"time": src["time"]})
        toa = mk(solar.toa_horizontal(times, cosz))
        zen, az = mk(zen), mk(az)

    if "rsds" in interp:
        if how["rsds"].method == "terrain":
            h_sun = methods.horizon_toward(t["horizon"], az)
            out["rsds"] = methods.shortwave_terrain(interp["rsds"], toa, zen, az, t["slope"], t["aspect"],
                                                    h_sun, t["svf"])
        else:
            out["rsds"] = interp["rsds"]

    svf = t["svf"] if target.has_terrain else 1.0
    d = how.get("rlds")
    if d is not None:
        if d.method == "elevation_emissivity":
            out["rlds"] = methods.longwave_elevation(interp["rlds"], interp["tas"], interp["hurs"],
                                                     out["tas"], out["hurs"], svf, opts.clear_sky_emissivity)
        elif d.method == "crawford_duchon":
            cloud = methods.cloud_fraction_crawford_duchon(interp["rsds"], toa, z_t)
            out["rlds"] = methods.longwave_parameterized(out["tas"], out["hurs"], cloud, svf, opts.clear_sky_emissivity)
        elif d.method == "interpolation":
            out["rlds"] = interp["rlds"]

    for v in ("pr", "prsn"):
        if v in interp:
            kind = how[v].parameters.get("remap", "bilinear")
            if kind == "bilinear":
                h = interp[v]
            else:
                ov = how["_overlap"]
                if kind == "conservative":
                    vals = remap.conservative(src[v], ov)
                else:
                    vals, fb = remap.bilinear_conserving(src[v], interp[v], ov)
                    p = how[v].parameters
                    p["fallback_fraction"] = round(p.get("fallback_fraction", 0.0)
                                                   + fb * src.sizes["time"] / how["_n_time"], 6)
                h = interp[v].copy(data=vals) if interp[v].dims == ("time", "y", "x") else \
                    xr.DataArray(vals, dims=("time", "y", "x"), coords={"time": src["time"]})
            if "_mass" in how[v].parameters:
                ov = how["_overlap"]
                how[v].parameters["_mass"][0] += float(remap.mass(h.transpose("time", "y", "x").values, ov).sum())
                how[v].parameters["_mass"][1] += float(remap.source_mass(src[v], ov).sum())
            if how[v].method == "gradient":
                h = h * methods.precipitation_factor(z_s, z_t, how[v].parameters["fraction_per_100m"])
            out[v] = h

    if "uas" in interp and "vas" in interp:
        out["uas"], out["vas"] = interp["uas"], interp["vas"]
        _, out["sfcWindDir"] = wind_speed_direction(interp["uas"], interp["vas"])
    elif "sfcWindDir" in interp:
        out["sfcWindDir"] = interp["sfcWindDir"]
    if "sfcWind" in interp:
        out["sfcWind"] = interp["sfcWind"]   # speed interpolated directly: components would shrink it
    if "clt" in interp:
        out["clt"] = interp["clt"]

    for v in out.data_vars:
        dims = ("time",) + sdims if "time" in out[v].dims else sdims
        out[v] = out[v].transpose(*dims)
    return out
