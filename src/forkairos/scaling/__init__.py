"""Scaling from the product grid to a target, only where it is needed and possible.

For each variable, :func:`plan` answers two questions and records the answer
(:class:`~forkairos.provenance.ScalingDecision`):

**Is it needed?** Not when the target model scales by itself (CHM), when the
target barely differs in altitude from the product cells (``relief_min_m``,
on the 90th percentile of |z_target - z_source|; 50 m is ~0.3 K at 6.5 K/km),
for shortwave when the terrain is almost flat and open (``slope_min_deg``), or
when there is no reliable terrain dependence (precipitation by default, SnowDA7
H-29; wind without a wind model). The altitude difference decides the vertical
corrections whatever the resolution ratio: a 1 km product on a 750 m target can
still differ by hundreds of metres. ``ratio_min`` (off by default) can add a
minimum resolution ratio.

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
from forkairos.units import dewpoint_from_relative_humidity, wind_components, wind_direction
from forkairos.vocabulary import PRESSURE_LEVEL

__all__ = ["ScalingOptions", "Target", "plan", "downscale", "diagnostics"]

MODELS_THAT_SCALE = {"chm": "CHM interpolates the forcing and applies its own lapse rates, "
                            "terrain radiation and wind model"}


@dataclass
class ScalingOptions:
    model: str = "generic"                  # "generic", "fsm2"; "chm" -> nothing is scaled
    ratio_min: float = 0.0                  # optional: source / target spacing below which only interpolate
    relief_min_m: float = 50.0              # p90 |z_t - z_s| below which altitude corrections are skipped
    slope_min_deg: float = 5.0              # median slope below which shortwave terrain correction is skipped
    lapse_rate: str | float = "auto"        # "auto" (pressure levels > product > fixed), "pressure_levels",
                                            # "levels_anchored", "product", "local", or K/m
    fixed_lapse_rate: float = 0.0065        # K m-1, used by "auto" when the product gives none
    precipitation_gradient: float | None = None   # fraction per 100 m; None = no gradient (default)
    precipitation_remap: str = "bilinear"   # or "conservative", "bilinear_conserving" (see scaling.remap)
    rlds_parameterization: str | None = None      # None = error if the product has no rlds; "crawford_duchon"
    clear_sky_emissivity: str = "konzelmann"      # or "gubler" (TopoSCALE/TopoPyScale); see methods.EMISSIVITY
    rlds_method: str = "interpolation"      # product longwave: "interpolation" (default after the 29-dic-2026 review:
                                            # interpolated, no physical correction), "auto" (rules: altitude
                                            # + sky view, or sky view, or none; the optional physical
                                            # correction) or "sky_view" (no altitude correction)
    chunk_days: int = 31
    # extrapolation beyond the pressure levels (operational limits, not physically validated):
    max_extrapolation_m: float = 500.0      # farther than this beyond the nearest level ...
    extrapolation_policy: str = "fallback"  # ... "fallback" (product/fixed lapse rate and constant q
                                            # there), "warn" (keep, with a warning) or "error"
    max_extrapolated_fraction: float = 0.10  # warning when more of the target is extrapolated at all
    allow_repeated_corrections: bool = False  # correct again a variable whose history already has
                                              # that correction (elevation, terrain radiation)


EXTRAPOLATION_POLICIES = ("fallback", "warn", "error")
RLDS_METHODS = ("auto", "sky_view", "interpolation")


# ----------------------------------------------------------------------------- diagnostics
def coverage(src: xr.Dataset | xr.DataArray, target: Target) -> dict:
    """Where the target sits against the product cells.

    Bilinear interpolation needs the target inside the rectangle of the cell centres; between
    the outer centres and the outer cell edges (half a cell) the nearest cell is used, which is
    still inside the product's own cells. A target point beyond the outer cell edges is outside
    the product: that is an error, never filled. Returns the boolean ``edge`` mask (nearest
    cell used) and its fraction."""
    lat, lon = np.asarray(src["lat"].values), np.asarray(src["lon"].values)
    if lat.ndim != 1 or lon.ndim != 1:
        raise ValueError("Horizontal interpolation needs a regular lat/lon product grid; this product is on a "
                         "projected grid (dims y, x, 2D lat/lon, e.g. WRF-SAAG): scaling it is not supported yet "
                         "(see docs/desarrollo/FUENTES_v03.md, projected grids)")
    if lat.size < 2 or lon.size < 2:
        raise ValueError(f"The product subset has {lat.size} x {lon.size} cells: bilinear interpolation needs "
                         "at least 2 x 2; enlarge the domain or its margin (pad_cells)")
    hlat = float(np.median(np.abs(np.diff(lat)))) / 2
    hlon = float(np.median(np.abs(np.diff(lon)))) / 2
    tlat, tlon = target.ds["lat"].values, target.ds["lon"].values
    eps = 1e-9
    in_centres = ((tlat >= lat.min() - eps) & (tlat <= lat.max() + eps)
                  & (tlon >= lon.min() - eps) & (tlon <= lon.max() + eps))
    in_cells = ((tlat >= lat.min() - hlat - eps) & (tlat <= lat.max() + hlat + eps)
                & (tlon >= lon.min() - hlon - eps) & (tlon <= lon.max() + hlon + eps))
    if not in_cells.all():
        n = int((~in_cells).sum())
        far = max(float(np.max(np.maximum(lat.min() - hlat - tlat, tlat - lat.max() - hlat), initial=0) * 111.2),
                  float(np.max(np.maximum(lon.min() - hlon - tlon, tlon - lon.max() - hlon), initial=0) * 111.2))
        raise ValueError(f"{n} of {in_cells.size} target cells/points lie outside the product cells (up to "
                         f"~{far:.1f} km beyond the outer cell edge): enlarge the domain or the download margin")
    edge = in_cells & ~in_centres
    return {"edge": edge, "edge_fraction": float(edge.mean())}


def _to_target(da: xr.DataArray, target: Target) -> xr.DataArray:
    """Bilinear interpolation of a (time,) lat, lon field to the target points.

    Between the outer cell centres and the outer cell edges the nearest cell is used
    (:func:`coverage`); beyond them it is an error. Missing values of the product are never
    filled: a NaN reaching a target inside the cell centres is an error naming the variable."""
    edge = coverage(da, target)["edge"]
    tlat, tlon = target.ds["lat"], target.ds["lon"]
    lat = xr.DataArray(tlat.values, dims=tlat.dims)
    lon = xr.DataArray(tlon.values, dims=tlon.dims)
    out = da.interp(lat=lat, lon=lon, method="linear").drop_vars(["lat", "lon"], errors="ignore")
    if edge.any():
        nearest = da.sel(lat=lat, lon=lon, method="nearest").drop_vars(["lat", "lon"], errors="ignore")
        out = out.where(~xr.DataArray(edge, dims=tlat.dims), nearest)
    if bool(out.isnull().any()):
        n = int(out.isnull().sum())
        raise ValueError(f"Missing values in the product for {da.name or 'a variable'}: {n} interpolated "
                         "values are NaN inside the product grid (data absent, not a domain edge); "
                         "they are not filled")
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
    cov = coverage(src, target)
    out = {
        "target_edge_nearest_fraction": round(cov["edge_fraction"], 4),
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
    if "zg" in src and src.sizes.get("plev", 0) >= 2:
        # where the target sits against the levels (time mean of their heights)
        zg = _to_target(src["zg"].mean("time"), target)
        z_t = target.ds["elevation"]
        lo, hi = zg.min("plev"), zg.max("plev")
        out["levels_below_fraction"] = round(float((z_t < lo).mean()), 4)
        out["levels_above_fraction"] = round(float((z_t > hi).mean()), 4)
        out["levels_extrapolation_max_m"] = round(float(np.maximum(lo - z_t, z_t - hi).clip(min=0).max()), 1)
        p_hpa = src["plev"].values / 100.0
        need = []
        if out["levels_above_fraction"] > 0:
            need.append(f"targets up to {float((z_t - hi).max()):.0f} m above the highest level "
                        f"({p_hpa.min():.0f} hPa, ~{float(hi.max()):.0f} m): a level above it would bracket them")
        if out["levels_below_fraction"] > 0:
            need.append(f"targets up to {float((lo - z_t).max()):.0f} m below the lowest level "
                        f"({p_hpa.max():.0f} hPa, ~{float(lo.min()):.0f} m): a level below it would bracket them")
        if need:
            out["levels_insufficient"] = "; ".join(need)
    return out


# ----------------------------------------------------------------------------- plan
def plan(src: xr.Dataset, target: Target, opts: ScalingOptions | None = None) -> tuple[list[ScalingDecision], dict]:
    opts = opts or ScalingOptions()
    if opts.extrapolation_policy not in EXTRAPOLATION_POLICIES:
        raise ValueError(f"extrapolation_policy must be one of {EXTRAPOLATION_POLICIES}")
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
    why_flat = (f"not needed: product spacing only {diag['spacing_ratio']} x the target (ratio_min)"
                if not fine else
                f"not needed: p90 |dz| = {diag['dz_p90_m']} m < {opts.relief_min_m} m "
                f"(~{0.0065 * diag['dz_p90_m']:.2f} K at 6.5 K/km)")

    # temperature
    if "tas" in present:
        if relief:
            gamma, why = _lapse_choice(src, opts)
            if gamma in ("pressure_levels", "levels_anchored"):
                cover = ""
                if "levels_below_fraction" in diag:
                    cover = (f"; target cells below the lowest level {100 * diag['levels_below_fraction']:.0f} %, "
                             f"above the highest {100 * diag['levels_above_fraction']:.0f} % "
                             f"(up to {diag['levels_extrapolation_max_m']:.0f} m beyond; extrapolated with "
                             "the gradient of the two nearest levels, clipped to the lapse-rate bounds)")
                add("tas", gamma, f"needed: p90 |dz| = {diag['dz_p90_m']} m; {why}{cover}",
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
        surf_ok, surf_basis = surface_humidity_verified(src)
        lev_ok, lev_basis = level_humidity_verified(src)
        levels_t = any(d.method in ("pressure_levels", "levels_anchored") for d in decisions)
        if relief and "hur" in src and "zg" in src and levels_t and lev_ok:
            add("hurs", "pressure_levels", "needed: relative humidity changes with altitude; vapour pressure "
                                           "of the levels interpolated (as its log) to the target altitude, "
                                           "over the target temperature", hur_basis=lev_basis)
        elif relief and "hur" in src and levels_t:      # levels present but their humidity not usable
            if surf_ok:
                add("hurs", "constant_specific_humidity",
                    f"needed: relative humidity changes with temperature; the pressure-level humidity is not "
                    f"used, its convention is not verified ({lev_basis}); fallback: specific humidity kept "
                    f"from the 2 m humidity ({surf_basis})", hur_basis=lev_basis, hurs_basis=surf_basis)
            else:
                add("hurs", "interpolation",
                    f"not possible: neither the pressure-level humidity ({lev_basis}) nor the 2 m humidity "
                    f"({surf_basis}) has a verified convention; interpolated only, no altitude correction",
                    hur_basis=lev_basis, hurs_basis=surf_basis)
        elif relief:
            add("hurs", "constant_specific_humidity",
                f"needed: relative humidity changes with temperature; specific humidity kept "
                f"(2 m humidity: {surf_basis})", hurs_basis=surf_basis)
        else:
            add("hurs", "interpolation", why_flat)
    if "tdps" in present or "hurs" in present:
        add("tdps", "derived", "recomputed at the target from tas and hurs")
    # terrain (slope, horizons): the same rule for the shortwave and for the sky view of the longwave
    terrain_needed = fine and target.has_terrain and not (
        diag.get("slope_median_deg", 0) < opts.slope_min_deg and diag.get("horizon_max_deg", 0) < opts.slope_min_deg)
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
                                   "Erbs diffuse split; incidence and horizon shading integrated over "
                                   "sub-intervals; sky view factor of the tilted surface; per unit of "
                                   "tilted surface")
    # longwave
    svf_note = " and sky view factor" if target.has_terrain else ""
    if opts.clear_sky_emissivity not in methods.EMISSIVITY:
        raise ValueError(f"clear_sky_emissivity must be one of {sorted(methods.EMISSIVITY)}")
    eps_params = {"clear_sky_emissivity": opts.clear_sky_emissivity,
                  "a_b_m": list(methods.EMISSIVITY[opts.clear_sky_emissivity])}
    if opts.rlds_method not in RLDS_METHODS:
        raise ValueError(f"rlds_method must be one of {RLDS_METHODS}")
    if "rlds" in present and opts.rlds_method == "interpolation":
        add("rlds", "interpolation", "rlds_method='interpolation' (the default): no altitude or terrain "
                                     "correction of the product longwave; rlds_method='auto' applies it")
    elif "rlds" in present and opts.rlds_method == "sky_view":
        if target.has_terrain:
            add("rlds", "terrain", "chosen by the user (rlds_method='sky_view'): sky view factor of the tilted "
                                   "surface, terrain emitting at air temperature; no altitude correction")
        else:
            add("rlds", "interpolation", "chosen by the user (rlds_method='sky_view'), but the target has no "
                                         "terrain: only interpolated")
    elif "rlds" in present:
        if relief:
            add("rlds", "elevation_emissivity",
                f"needed: altitude changes T and humidity; clear-sky emissivity recomputed{svf_note}, cloud part kept",
                **eps_params)
        elif terrain_needed:
            add("rlds", "terrain",
                f"needed: median slope {diag['slope_median_deg']} deg, horizons up to {diag['horizon_max_deg']} deg; "
                f"sky view factor of the tilted surface, terrain emitting at air temperature; no altitude "
                f"correction ({why_flat.removeprefix('not needed: ')})")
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
    wind = present | ({"sfcWindDir"} if {"uas", "vas"} <= present else set())   # direction is always given
    for v in ("sfcWind", "sfcWindDir", "uas", "vas"):
        if v in wind:
            add(v, "interpolation", "not possible without a wind model (WindNinja/WindMapper)"
                + {"sfcWind": "; mean scalar speed, interpolated as a scalar",
                   "uas": "; component of the mean wind vector (not rescaled: its magnitude can be below "
                          "the mean speed)",
                   "vas": "; component of the mean wind vector (not rescaled: its magnitude can be below "
                          "the mean speed)",
                   "sfcWindDir": "; direction of the mean wind vector, undefined (NaN) where that vector "
                                 "is practically null"}[v])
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
    return "bilinear_conserving", ("bilinear rescaled per source cell, contribution by contribution "
                                   "(conserves mass over the covered target at every step; the raster mean "
                                   "over a source cell is not exactly its value)")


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
                                   "altitude (vertical interpolation as in TopoSCALE); misses surface "
                                   "inversions and the boundary layer")
    if choice == "levels_anchored":
        if not has_levels:
            raise ValueError("lapse_rate='levels_anchored' needs ta and zg on at least two levels")
        return "levels_anchored", ("possible: product 2 m temperature plus the difference the pressure levels "
                                   "give between the target and the cell altitude (keeps the surface signal "
                                   "of tas, the levels give the vertical gradient)")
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


_ELEVATION_METHODS = {"lapse_rate", "pressure_levels", "levels_anchored", "hypsometric", "standard_atmosphere",
                      "constant_specific_humidity", "elevation_emissivity", "gradient"}


def _history_steps(d: ScalingDecision, target: Target) -> list[str]:
    """What ``d`` does to its variable, as history steps (``schema.HISTORY_ATTR``)."""
    if d.method == "none":
        return []
    where = f"{target.kind} {target.crs} {target.ds.attrs.get('resolution_m', '')}".strip()
    remap_ = d.parameters.get("remap", "bilinear")
    out = [f"horizontal_interpolation: {remap_} to {where}"]
    if d.method == "derived":
        return [f"derived: {d.reason}"]
    if d.method in _ELEVATION_METHODS:
        out.append(f"elevation: {d.method}")
    if d.method == "terrain" or (d.method in ("elevation_emissivity", "crawford_duchon") and target.has_terrain):
        out.append("terrain_radiation: " + ("incidence, shading, sky view" if d.variable == "rsds"
                                            else "sky view factor"))
    if d.method == "crawford_duchon":
        out.insert(1, "parameterized: longwave from daily cloud fraction (Crawford-Duchon inspired)")
    return out


def _fallback_lapse(src: xr.Dataset, opts: ScalingOptions):
    """The existing alternative to the levels: the product's lapse rate, else the fixed one."""
    if "tas_lapse_rate" in src:
        return "product", "lapse rate of the product"
    return float(opts.fixed_lapse_rate), f"fixed lapse rate {opts.fixed_lapse_rate:.4f} K/m"


def level_humidity_verified(src: xr.Dataset) -> tuple[bool, str]:
    """Whether the pressure-level ``hur`` is known to be over liquid water, from
    ``forkairos_hur_basis`` set by the adapters (decision of 29-dic-2026: level humidity of
    an unconfirmed convention is not used)."""
    basis = str(src.attrs.get("forkairos_hur_basis", "not stated"))
    return basis.startswith("liquid water"), basis


def surface_humidity_verified(src: xr.Dataset) -> tuple[bool, str]:
    """Whether the 2 m relative humidity is known to be over liquid water (the canonical
    convention), from ``forkairos_hurs_basis`` set by the adapters."""
    basis = str(src.attrs.get("forkairos_hurs_basis", "not stated"))
    return basis.startswith("liquid water"), basis


# ----------------------------------------------------------------------------- apply
def downscale(src: xr.Dataset, target: Target, opts: ScalingOptions | None = None,
              provenance: Provenance | None = None) -> tuple[xr.Dataset, Provenance]:
    """Scale an intermediate dataset to ``target`` following :func:`plan`."""
    run = _Run(src, target, opts, provenance)
    if run.parts is None:
        return src, run.prov
    out = xr.concat([run.finish_part(part) for part in run.parts], dim="time", data_vars="minimal",
                    coords="minimal", compat="override", join="exact")
    prov = run.close()
    # the writers refuse an invalid dataset; say it here too, so that in-memory use is not silent
    errors = schema.validate(out).errors
    if errors:
        prov.notes.append("WARNING: the scaled dataset does not pass validation, and no writer will accept it: "
                          + "; ".join(map(str, errors)))
    return out, prov


def downscale_to_file(src: xr.Dataset, target: Target, path, opts: ScalingOptions | None = None,
                      provenance: Provenance | None = None, require: tuple[str, ...] = ()):
    """Like :func:`downscale` followed by :func:`forkairos.io.write_intermediate`, but each
    chunk of ``opts.chunk_days`` is written as soon as it is scaled, so the whole output
    is never in memory. The result is the same file (data, coordinates and metadata).

    Each chunk is validated before it is written (the period, checked on ``src``, is not
    rechecked per chunk); the file is written under a temporary name and renamed at the end,
    so a failure leaves no partial file. Returns ``(path, provenance)``.
    """
    from forkairos import io
    run = _Run(src, target, opts, provenance)
    if run.parts is None:
        raise ValueError(f"model {run.opts.model!r} scales by itself: nothing to write "
                         "(use downscale, which returns the source unchanged)")
    with io.IncrementalWriter(path, step=run.step) as w:
        for part in run.parts:
            w.append(run.finish_part(part), require=require)
        prov = run.close()
        w.commit(prov)
    return w.path, prov


class _Run:
    """One scaling run: the plan and its checks, then the chunks one by one, then the
    provenance; shared by :func:`downscale` and :func:`downscale_to_file`."""

    def __init__(self, src, target, opts, provenance):
        self.src, self.target = src, target
        self.opts = opts = opts or ScalingOptions()
        self.prov, self.parts, self.step = self._prepare(src, target, opts, provenance)

    def _prepare(self, src, target, opts, provenance):
        from forkairos.schema import IncompatibleFormat, format_problem
        if (fp := format_problem(src)) is not None:
            raise IncompatibleFormat(fp)
        decisions, diag = plan(src, target, opts)
        missing = [d for d in decisions if d.method == "missing"]
        if missing:
            raise ValueError("; ".join(f"{d.variable}: {d.reason}" for d in missing))
        steps = {d.variable: _history_steps(d, target) for d in decisions}
        repeated = []
        for v, st in steps.items():
            if v in src:
                done = schema.history_categories(src[v]) & set(schema.REPEAT_GUARDED)
                again = done & {s.split(":", 1)[0] for s in st}
                if again:
                    repeated.append(f"{v} ({', '.join(sorted(again))}: {' | '.join(schema.history(src[v]))})")
        if repeated and not opts.allow_repeated_corrections:
            raise ValueError("These variables already went through the correction the plan would apply again: "
                             + "; ".join(repeated) + ". Use the product before that correction, or set "
                             "ScalingOptions(allow_repeated_corrections=True) if it is intended")
        prov = provenance or Provenance(product=src.attrs.get("product", "unknown"))
        prov.scaling = decisions
        prov.config = {**prov.config, "scaling_options": asdict(opts), "scaling_diagnostics": diag,
                       "target": {"kind": target.kind, "crs": target.crs, **target.ds.attrs}}
        if diag.get("target_edge_nearest_fraction", 0) > 0:
            prov.notes.append(f"{100 * diag['target_edge_nearest_fraction']:.1f} % of the target lies between the "
                              "outer product cell centres and the outer cell edges: nearest cell used there "
                              "(no bilinear neighbour); never beyond the product cells")
        covered = target.ds.attrs.get("horizon_margin_covered_fraction", 1.0)
        if covered < 1.0:
            prov.notes.append(f"WARNING: the DEM covers only {100 * covered:.1f} % of the horizon margin "
                              f"({target.ds.attrs.get('horizon_buffer_m')} m): horizons near the edge are "
                              "underestimated (no obstruction assumed where the DEM is missing)")

        self.decisions, self.diag, self.steps, self.repeated = decisions, diag, steps, repeated
        if opts.model.lower() in MODELS_THAT_SCALE:
            return prov, None, None

        how = {d.variable: d for d in decisions}
        times = pd.DatetimeIndex(src["time"].values)
        step = times[1] - times[0] if len(times) > 1 else pd.Timedelta(hours=1)
        # chunks of whole days of intervals (a flux stamped D+1 00:00 belongs to day D), so
        # daily quantities (the Crawford-Duchon cloud fraction) never see a split day
        starts = (times - step).floor("D")
        day_index = (starts - starts[0]).days // opts.chunk_days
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
        self.how = how
        parts = (_apply(src.isel(time=np.where(day_index == k)[0]), target, how, opts)
                 for k in np.unique(day_index))
        return prov, parts, step

    def finish_part(self, out: xr.Dataset) -> xr.Dataset:
        """A scaled chunk with its history, the target coordinates and the global attributes."""
        src, target, steps = self.src, self.target, self.steps
        for v in out.data_vars:
            recomputed = steps.get(v, [""])[0].startswith("derived")      # history starts again
            base_da = src[v] if v in src and not recomputed else xr.DataArray()
            out[v] = schema.with_history(out[v], *steps.get(v, []), base=base_da)
        out = out.assign_coords({c: target.ds[c] for c in target.ds.coords if c != "azimuth"})
        out["orog"] = target.ds["elevation"]
        attrs = {k: v for k, v in src.attrs.items()
                 if k not in ("Conventions", "forkairos_format", "product", "scaled_to", "crs")}
        out = schema.finalize(out, product=src.attrs.get("product", "unknown"), **attrs,
                              scaled_to=f"{target.kind} {target.crs} {target.ds.attrs.get('resolution_m', '')}".strip(),
                              crs=str(target.crs))
        if "x" in out.coords:
            out["x"].attrs = target.ds["x"].attrs
            out["y"].attrs = target.ds["y"].attrs
        return out

    def close(self) -> Provenance:
        """The provenance, once every chunk went through (fractions and mass are accumulated)."""
        prov, decisions, how, diag, opts, repeated = (self.prov, self.decisions, self.how, self.diag,
                                                      self.opts, self.repeated)
        if repeated:
            prov.notes.append("WARNING: corrections applied again (allow_repeated_corrections=True): " + "; ".join(repeated))
        for d in decisions:
            m = d.parameters.pop("_mass", None)
            if m is not None and m[1] > 0:
                d.parameters["mass_ratio"] = round(m[0] / m[1], 6)   # target / source, before any gradient
                if len(m) > 2:
                    d.parameters["mass_ratio_after_gradient"] = round(m[2] / m[1], 6)
            for k in [k for k in d.parameters if k.startswith("_max_")]:
                d.parameters[k[5:]] = round(d.parameters.pop(k), 1)
        t_dec = how.get("tas")
        if t_dec is not None and t_dec.method in ("pressure_levels", "levels_anchored"):
            p = t_dec.parameters
            ex = p.get("extrapolated_fraction", 0.0)
            if ex > opts.max_extrapolated_fraction:
                prov.notes.append(f"WARNING: {100 * ex:.0f} % of the target temperatures were extrapolated beyond "
                                  f"the pressure levels asked for (warning above {100 * opts.max_extrapolated_fraction:.0f} %; "
                                  "see the tas decision); " + diag.get("levels_insufficient", "ask for levels that "
                                                                       "bracket the target altitudes"))
            far = p.get("beyond_max_extrapolation_fraction", 0.0)
            if far > 0:
                what = {"fallback": f"replaced there by {p.get('fallback_method')} temperature and constant "
                                    "specific humidity", "warn": "kept"}[opts.extrapolation_policy]
                prov.notes.append(f"WARNING: {100 * far:.2f} % of the target values lie more than "
                                  f"{opts.max_extrapolation_m:.0f} m beyond the pressure levels: {what} "
                                  f"(extrapolation_policy={opts.extrapolation_policy!r})")
        l_dec = how.get("rlds")
        if l_dec is not None and l_dec.parameters.get("negative_cloud_term_fraction", 0) > 0:
            prov.notes.append(
                f"rlds (elevation_emissivity): the product's all-sky emissivity is below the "
                f"{opts.clear_sky_emissivity} clear-sky one in {100 * l_dec.parameters['negative_cloud_term_fraction']:.1f} % "
                "of the values, so the 'cloud part' carried to the target is negative there (a bias of the "
                "clear-sky formula, not cloud; as in TopoSCALE/TopoPyScale, it is not clipped). Minimum effective "
                f"emissivity at the target {l_dec.parameters.get('effective_emissivity_min')}. Known limitation at "
                "high, dry sites; rlds_method='sky_view' or 'interpolation' avoids the altitude correction")
        h_dec = how.get("hurs")
        if h_dec is not None and h_dec.parameters.get("below_1_percent_fraction", 0) > 0:
            prov.notes.append(f"WARNING: {100 * h_dec.parameters['below_1_percent_fraction']:.3f} % of the scaled "
                              "relative humidity is below 1 % (check the pressure-level humidity and the extrapolation)")
        return prov


def _acc(params: dict, key: str, value: float, weight: float) -> None:
    """Accumulate a time-weighted fraction over the chunks."""
    params[key] = round(params.get(key, 0.0) + value * weight, 6)


def _apply(src: xr.Dataset, target: Target, how: dict, opts: ScalingOptions) -> xr.Dataset:
    t = target.ds
    sdims = target.spatial_dims
    z_t = t["elevation"]
    z_s = _to_target(src["orog"], target)
    out = xr.Dataset()
    w = src.sizes["time"] / how["_n_time"]              # weight of this chunk in the fractions
    interp = {v: _to_target(src[v], target) for v in src.data_vars if v not in ("orog",)}
    levels_t = far = None
    if "tas" in how and how["tas"].method in ("pressure_levels", "levels_anchored"):
        levels_t = methods.levels_at_height(interp["ta"], interp["zg"], z_t,
                                            gradient_bounds=methods.TEMPERATURE_GRADIENT_BOUNDS)
        p = how["tas"].parameters
        below, above = float(levels_t["below"].mean()), float(levels_t["above"].mean())
        _acc(p, "extrapolated_fraction", below + above, w)
        _acc(p, "extrapolated_below_fraction", below, w)
        _acc(p, "extrapolated_above_fraction", above, w)
        dist = levels_t["distance"]
        if how["tas"].method == "levels_anchored":       # the cell altitude is read from the levels too
            levels_s = methods.levels_at_height(interp["ta"], interp["zg"], z_s,
                                                gradient_bounds=methods.TEMPERATURE_GRADIENT_BOUNDS)
            dist = np.maximum(dist, levels_s["distance"])
        p["_max_extrapolation_max_m"] = max(p.get("_max_extrapolation_max_m", 0.0), float(dist.max()))
        far = dist > opts.max_extrapolation_m
        nfar = float(far.mean())
        _acc(p, "beyond_max_extrapolation_fraction", nfar, w)
        if nfar > 0 and opts.extrapolation_policy == "error":
            raise ValueError(f"{100 * nfar:.2f} % of the target values lie more than {opts.max_extrapolation_m:.0f} m "
                             f"beyond the pressure levels (up to {float(dist.max()):.0f} m); "
                             "extrapolation_policy='error'. Ask for levels that bracket the target, raise "
                             "max_extrapolation_m, or use extrapolation_policy='fallback'")
        if opts.extrapolation_policy != "fallback" or nfar == 0:
            far = None
        else:
            fb, why = _fallback_lapse(src, opts)
            p["fallback_method"] = why
            _acc(p, "fallback_fraction", nfar, w)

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
            out["tas"] = levels_t["value"]
        elif d.method == "levels_anchored":
            out["tas"] = interp["tas"] + (levels_t["value"] - levels_s["value"])
        else:
            out["tas"] = interp["tas"]
        if far is not None:                               # too far beyond the levels: fallback there
            g = interp["tas_lapse_rate"] if fb == "product" else fb
            out["tas"] = out["tas"].where(~far, methods.lapse_temperature(interp["tas"], z_s, z_t, g))
    # pressure
    d = how["ps"]
    if d.method == "hypsometric":
        out["ps"] = methods.pressure_hypsometric(interp["ps"], interp["tas"], out["tas"], z_s, z_t)
    elif d.method == "standard_atmosphere":
        out["ps"] = methods.pressure_standard_atmosphere(z_t).broadcast_like(out["tas"]) \
            if "tas" in out else methods.pressure_standard_atmosphere(z_t)
    else:
        out["ps"] = interp["ps"]
    # humidity (relative to liquid water throughout)
    if "hurs" in interp:
        if how["hurs"].method == "pressure_levels":
            out["hurs"], r = methods.humidity_from_levels(interp["hur"], interp["ta"], interp["zg"], z_t, out["tas"])
            _acc(how["hurs"].parameters, "extrapolated_fraction", float((r["below"] | r["above"]).mean()), w)
            if far is not None:                           # same cells as the temperature fallback
                ok, basis = surface_humidity_verified(src)
                if not ok:
                    raise ValueError("The temperature fallback beyond the pressure levels needs the humidity "
                                     "fallback (constant specific humidity), but the convention of the "
                                     f"product's 2 m humidity is not verified ({basis}); use "
                                     "extrapolation_policy='warn' or 'error', or levels that bracket the target")
                ps_s = interp["ps"] if "ps" in interp else methods.pressure_standard_atmosphere(z_s)
                q_const = methods.humidity_constant_q(interp["hurs"], interp["tas"], ps_s, out["tas"], out["ps"])
                out["hurs"] = out["hurs"].where(~far, q_const)
                how["hurs"].parameters["fallback_basis"] = basis
            _acc(how["hurs"].parameters, "below_1_percent_fraction", float((out["hurs"] < 1.0).mean()), w)
        elif how["hurs"].method == "constant_specific_humidity":
            ps_s = interp["ps"] if "ps" in interp else methods.pressure_standard_atmosphere(z_s)
            out["hurs"] = methods.humidity_constant_q(interp["hurs"], interp["tas"], ps_s, out["tas"], out["ps"])
        else:
            out["hurs"] = interp["hurs"]
        out["tdps"] = dewpoint_from_relative_humidity(out["tas"], out["hurs"])

    # solar geometry, only if a radiation method needs it
    times = pd.DatetimeIndex(src["time"].values)
    step = float((times[1] - times[0]).total_seconds()) if len(times) > 1 else 3600.0
    needs_toa = how.get("rsds") and how["rsds"].method == "terrain" or \
        how.get("rlds") and how["rlds"].method == "crawford_duchon"
    if needs_toa:
        shape = tuple(t.sizes[dm] for dm in sdims)
        cosz, _, _ = solar.interval_mean_position(times, t["lat"].values.ravel(), t["lon"].values.ravel(), step)
        toa = xr.DataArray(solar.toa_horizontal(times, cosz).reshape((len(times),) + shape),
                           dims=("time",) + sdims, coords={"time": src["time"]})

    if "rsds" in interp:
        if how["rsds"].method == "terrain":
            beam, low = methods.interval_beam_factor(times, t["lat"].values, t["lon"].values, step,
                                                     t["slope"], t["aspect"], t["horizon"])
            beam, low = beam.assign_coords(time=src["time"]), low.assign_coords(time=src["time"])
            out["rsds"], capped = methods.shortwave_terrain_interval(interp["rsds"], toa, beam, low, t["svf"])
            _acc(how["rsds"].parameters, "beam_ratio_capped_fraction", capped, w)
        else:
            out["rsds"] = interp["rsds"]

    svf = t["svf"] if target.has_terrain else 1.0
    d = how.get("rlds")
    if d is not None:
        if d.method == "elevation_emissivity":
            info = {}
            out["rlds"] = methods.longwave_elevation(interp["rlds"], interp["tas"], interp["hurs"],
                                                     out["tas"], out["hurs"], svf, opts.clear_sky_emissivity, info)
            _acc(d.parameters, "emissivity_clipped_fraction", info["emissivity_clipped_fraction"], w)
            _acc(d.parameters, "negative_cloud_term_fraction", info["negative_cloud_term_fraction"], w)
            d.parameters["effective_emissivity_min"] = round(min(d.parameters.get("effective_emissivity_min", 1.0),
                                                                 info["effective_emissivity_min"]), 3)
        elif d.method == "terrain":                       # sky view only: no altitude correction
            out["rlds"] = methods.longwave_sky_view(interp["rlds"], interp["tas"], svf)
        elif d.method == "crawford_duchon":
            # the shortwave is the product's, interpolated: its clear-sky reference is at the cell altitude
            cloud = methods.cloud_fraction_crawford_duchon(interp["rsds"], toa, z_s)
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
                    _acc(how[v].parameters, "fallback_fraction", fb, w)
                h = interp[v].copy(data=vals) if interp[v].dims == ("time", "y", "x") else \
                    xr.DataArray(vals, dims=("time", "y", "x"), coords={"time": src["time"]})
            mass = how[v].parameters.get("_mass")
            if mass is not None:
                ov = how["_overlap"]
                mass[0] += float(remap.mass(h.transpose("time", "y", "x").values, ov).sum())
                mass[1] += float(remap.source_mass(src[v], ov).sum())
            if how[v].method == "gradient":
                bounds = (0.5, 1.5)
                raw = 1.0 + how[v].parameters["fraction_per_100m"] * (z_t - z_s) / 100.0
                _acc(how[v].parameters, "factor_clipped_fraction",
                     float(((raw < bounds[0]) | (raw > bounds[1])).mean()), w)
                h = h * methods.precipitation_factor(z_s, z_t, how[v].parameters["fraction_per_100m"], bounds)
                if mass is not None:
                    if len(mass) == 2:
                        mass.append(0.0)
                    mass[2] += float(remap.mass(h.transpose("time", "y", "x").values, how["_overlap"]).sum())
            out[v] = h

    # wind: sfcWind is the mean scalar speed (interpolated as a scalar), uas/vas the components of
    # the mean vector (interpolated, not rescaled); the direction is the mean vector's, NaN where
    # that vector is practically null (components that cancel), never invented
    if "uas" not in interp and {"sfcWind", "sfcWindDir"} <= set(src.data_vars):
        u, v = wind_components(src["sfcWind"], src["sfcWindDir"])      # angles are not interpolated
        interp["uas"], interp["vas"] = _to_target(u, target), _to_target(v, target)
    if "uas" in interp and "vas" in interp:
        out["uas"], out["vas"] = interp["uas"], interp["vas"]
        out["sfcWindDir"] = wind_direction(interp["uas"], interp["vas"], interp.get("sfcWind"))
        n = int(out["sfcWindDir"].isnull().sum())
        if "sfcWindDir" in how:
            _acc(how["sfcWindDir"].parameters, "undefined_fraction", n / out["sfcWindDir"].size, w)
    if "sfcWind" in interp:
        out["sfcWind"] = interp["sfcWind"]
    if "clt" in interp:
        out["clt"] = interp["clt"]

    for v in out.data_vars:
        dims = ("time",) + sdims if "time" in out[v].dims else sdims
        out[v] = out[v].transpose(*dims)
    return out
