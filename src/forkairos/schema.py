"""The forkairos intermediate format: how to build it and how to check it.

An intermediate dataset is what every adapter returns and every scaling step
and writer accepts:

- dimensions ``time`` plus either ``(lat, lon)`` (regular geographic grid),
  ``(y, x)`` (projected grid, with 2D ``lat``/``lon`` coordinates) or ``point``;
- variables from :mod:`forkairos.vocabulary`, in canonical units, with CF
  attributes;
- static ``orog``: altitude of each source cell, required for any scaling;
- global attributes ``forkairos_format``, ``product`` and ``Conventions``.

:func:`validate` returns a :class:`Report` instead of failing on the first
problem, so that a caller (or a future interface) can show everything at once.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import vocabulary

# "2" (29-dic-2026): hur over liquid water (was ECMWF's mixed phase), dates mean whole
# days of end-labelled intervals with the period in time_coverage_* attributes.
# Older files are refused (forkairos.io.open_intermediate, migrate_v1).
FORMAT_VERSION = "2"


# Per-variable processing history: steps "category: detail", oldest first, joined by " | ".
# Categories: native (as the product delivers it), bias_corrected_external, derived,
# horizontal_interpolation, regrid, elevation, terrain_radiation, parameterized.
HISTORY_ATTR = "forkairos_history"
# a variable that already went through one of these is not corrected again by default
REPEAT_GUARDED = ("elevation", "terrain_radiation")
HISTORY_CATEGORIES = ("native", "bias_corrected_external", "derived", "horizontal_interpolation", "regrid",
                      "elevation", "terrain_radiation", "parameterized", "humidity_clip",
                      "humidity_negative")


def history(da: xr.DataArray) -> list[str]:
    h = str(da.attrs.get(HISTORY_ATTR, "")).strip()
    return [s.strip() for s in h.split(" | ")] if h else []


def history_categories(da: xr.DataArray) -> set[str]:
    return {s.split(":", 1)[0].strip() for s in history(da)}


def with_history(da: xr.DataArray, *steps: str, base: xr.DataArray | None = None) -> xr.DataArray:
    """``da`` with the history of ``base`` (default: its own) followed by ``steps``."""
    h = history(da if base is None else base) + [s for s in steps if s]
    return da.assign_attrs({HISTORY_ATTR: " | ".join(h)})


class IncompatibleFormat(ValueError):
    """An intermediate file of another format version."""


def format_problem(ds: xr.Dataset) -> str | None:
    """Why ``ds`` cannot be used as the current format (None: it can). A dataset without the
    attribute (built in memory) is accepted; a file written by forkairos always has it."""
    v = ds.attrs.get("forkairos_format")
    if v is None or str(v) == FORMAT_VERSION:
        return None
    return (f"forkairos_format {v!r}, this forkairos reads {FORMAT_VERSION!r}: the meaning of some variables "
            "changed (hur over liquid water, whole-day periods). Regenerate the file from its source product, "
            "or try forkairos.io.migrate_v1, which converts it only when its provenance establishes the "
            "original conventions")
# physical period of the data (interval bounds) and its step, set by the adapters
COVERAGE_ATTRS = ("time_coverage_start", "time_coverage_end", "time_coverage_resolution")
SPATIAL_LAYOUTS = (("lat", "lon"), ("y", "x"), ("point",))


@dataclass
class Issue:
    level: str          # "error" or "warning"
    variable: str | None
    message: str

    def __str__(self) -> str:
        where = f"[{self.variable}] " if self.variable else ""
        return f"{self.level.upper()}: {where}{self.message}"


@dataclass
class Report:
    issues: list[Issue] = field(default_factory=list)
    time_step: pd.Timedelta | None = None

    def add(self, level: str, variable: str | None, message: str) -> None:
        self.issues.append(Issue(level, variable, message))

    @property
    def errors(self) -> list[Issue]:
        return [i for i in self.issues if i.level == "error"]

    @property
    def warnings(self) -> list[Issue]:
        return [i for i in self.issues if i.level == "warning"]

    @property
    def ok(self) -> bool:
        return not self.errors

    def raise_if_errors(self) -> None:
        if self.errors:
            raise ValueError("Invalid forkairos dataset:\n" + "\n".join(map(str, self.errors)))

    def __str__(self) -> str:
        if not self.issues:
            return "OK: no issues"
        return "\n".join(map(str, self.issues))


def spatial_dims(ds: xr.Dataset) -> tuple[str, ...]:
    for layout in SPATIAL_LAYOUTS:
        if all(d in ds.dims for d in layout):
            return layout
    raise ValueError(f"No spatial layout found in dims {tuple(ds.dims)}; expected one of {SPATIAL_LAYOUTS}")


def finalize(ds: xr.Dataset, product: str, **global_attrs: str) -> xr.Dataset:
    """Set canonical CF attributes on every known variable and the global attributes.

    Does not convert anything: values must already be in canonical units.
    """
    ds = ds.copy()
    for name in ds.data_vars:
        if name in vocabulary.VARIABLES:
            own = {k: v for k, v in ds[name].attrs.items() if k.startswith("forkairos_")}
            ds[name].attrs = {**vocabulary.VARIABLES[name].attrs(), **own}
            if HISTORY_ATTR not in ds[name].attrs:
                ds[name].attrs[HISTORY_ATTR] = "native"
    if "lat" in ds.coords:
        ds["lat"].attrs = {"standard_name": "latitude", "units": "degrees_north"}
    if "lon" in ds.coords:
        ds["lon"].attrs = {"standard_name": "longitude", "units": "degrees_east"}
    if "time" in ds.coords:
        ds["time"].attrs = {"standard_name": "time", "axis": "T"}
    kept = {k: v for k, v in ds.attrs.items()
            if k in COVERAGE_ATTRS or (k.startswith("forkairos_") and k != "forkairos_format")}
    ds.attrs = {
        "Conventions": "CF-1.8",
        "forkairos_format": FORMAT_VERSION,
        "product": product,
        **kept,
        **{k: str(v) for k, v in global_attrs.items()},
    }
    return ds


def validate(ds: xr.Dataset, require: tuple[str, ...] = (), humidity: str = "error") -> Report:
    """Check structure, metadata, units and physical ranges of an intermediate dataset.

    Parameters
    ----------
    require : variable names that must be present (e.g. ``vocabulary.SNOW_MODEL_CORE``).
    humidity : ``"error"`` (default), ``"clip"`` or ``"preserve"`` (:mod:`forkairos.humidity`).
        With ``"clip"`` or ``"preserve"``, ``hurs`` above the accepted range is a warning, not an
        error: the file keeps the product's values; with ``"clip"`` the forcing prepared from it
        limits them to 100 %, with ``"preserve"`` it keeps them too.
    """
    rep = Report()

    # Structure
    try:
        sdims = spatial_dims(ds)
    except ValueError as exc:
        rep.add("error", None, str(exc))
        sdims = ()
    if "time" not in ds.dims:
        rep.add("error", None, "Missing 'time' dimension")
    for c in ("lat", "lon"):
        if c not in ds.coords:
            rep.add("error", None, f"Missing coordinate {c!r}")
    if (fp := format_problem(ds)) is not None:
        rep.add("error", None, fp)
    for key in ("forkairos_format", "product"):
        if key not in ds.attrs:
            rep.add("warning", None, f"Missing global attribute {key!r} (use schema.finalize)")

    # Time axis
    if "time" in ds.coords and ds.sizes.get("time", 0) > 1:
        t = pd.DatetimeIndex(ds["time"].values)
        if not t.is_monotonic_increasing:
            rep.add("error", None, "Time is not monotonically increasing")
        if t.has_duplicates:
            rep.add("error", None, "Time has duplicated stamps")
        steps = pd.Series(t[1:] - t[:-1]).value_counts()
        rep.time_step = steps.index[0]
        if len(steps) > 1:
            rep.add("error", None, f"Irregular time step: {dict(steps.head(3))}")
    if "time" in ds.coords and "time_coverage_start" in ds.attrs:
        from forkairos.adapters.base import coverage_problems
        try:
            step = pd.Timedelta(ds.attrs["time_coverage_resolution"])
            lo = pd.Timestamp(ds.attrs["time_coverage_start"])
            hi = pd.Timestamp(ds.attrs["time_coverage_end"])
            expected = pd.date_range(lo + step, hi, freq=step)
        except (KeyError, ValueError) as exc:
            rep.add("error", None, f"Unreadable time coverage attributes: {exc}")
        else:
            for p in coverage_problems(ds["time"].values, expected):
                rep.add("error", None, f"Period {lo}..{hi} not complete: {p}")

    # Required and static variables
    if "orog" not in ds:
        rep.add("error", "orog", "Missing source cell altitude: elevation-based scaling is impossible")
    elif "time" in ds["orog"].dims:
        rep.add("error", "orog", "'orog' must be static (no time dimension)")
    for name in require:
        if name not in ds:
            rep.add("error", name, "Required variable is missing")

    # Each variable
    for name, da in ds.data_vars.items():
        if name not in vocabulary.VARIABLES:
            rep.add("warning", name, "Not in the canonical vocabulary; writers will ignore it")
            continue
        var = vocabulary.VARIABLES[name]
        units = da.attrs.get("units")
        if units != var.units:
            rep.add("error", name, f"Units {units!r}, expected {var.units!r}")
        if da.attrs.get("standard_name") != var.standard_name:
            rep.add("warning", name, f"standard_name should be {var.standard_name!r}")
        if not var.static and "time" not in da.dims:
            rep.add("error", name, "Time-varying variable without 'time' dimension")
        if sdims and not all(d in da.dims for d in sdims):
            rep.add("error", name, f"Missing spatial dimensions {sdims}")

        values = np.asarray(da.values, dtype="float64")
        n_nan = int(np.isnan(values).sum())
        n_inf = int(np.isinf(values).sum())
        if n_nan and name == "sfcWindDir":
            rep.add("warning", name, f"{n_nan} undefined directions ({100 * n_nan / values.size:.3g} %): "
                                     "calm, or a practically null mean vector")
        elif n_nan:
            rep.add("error", name, f"{n_nan} NaN values ({100 * n_nan / values.size:.2f} %)")
        if n_inf:
            rep.add("error", name, f"{n_inf} infinite values ({100 * n_inf / values.size:.2f} %)")
        finite = values[np.isfinite(values)]
        if finite.size:
            lo, hi = var.valid_range
            vmin, vmax = float(finite.min()), float(finite.max())
            if name == "hurs" and humidity in ("clip", "preserve") and vmin >= lo and vmax > hi:
                n_hi = int((finite > hi).sum())
                rep.add("warning", name,
                        f"{n_hi} values above {hi:g} % (maximum {vmax:.4g} %), kept as the product gives them; "
                        + ("humidity policy 'clip': limited to 100 % when a forcing is prepared" if humidity == "clip"
                           else "humidity policy 'preserve': kept in the forcings too (supersaturated air)"))
            elif vmin < lo or vmax > hi:
                rep.add("error", name,
                        f"Values {vmin:.4g} to {vmax:.4g} outside the accepted range {lo:g} to {hi:g} {var.units}"
                        + (" (humidity above saturation in the product: humidity policy 'clip' limits it to "
                           "100 %, 'preserve' keeps it; see forkairos.humidity)" if name == "hurs" and vmax > hi and vmin >= lo else "")
                        + (" (negative humidity in the product: see the negative-humidity policies "
                           "'clip_zero' and 'interpolate', forkairos.humidity)"
                           if name in ("huss", "hurs") and vmin < 0 else "")
                        + (" (air with almost no water vapour: the dew point of such air is not defined; "
                           "with the negative-humidity policy 'clip_zero' every treated value gives it)"
                           if name == "tdps" and vmin < lo else ""))
    _cross_checks(ds, rep)
    return rep


def _frac(mask: xr.DataArray) -> float:
    return float(mask.mean()) if mask.size else 0.0


def _cross_checks(ds: xr.Dataset, rep: Report) -> None:
    """Consistency between variables: values each plausible alone can be inconsistent together."""
    if {"pr", "prsn"} <= set(ds.data_vars):
        f = _frac(ds["prsn"] > ds["pr"] * (1 + 1e-6) + 1e-9)
        if f:
            rep.add("error", "prsn", f"Snowfall above total precipitation in {100 * f:.3g} % of the values")
    if {"tas", "tdps"} <= set(ds.data_vars):
        f = _frac(ds["tdps"] > ds["tas"] + 0.5)
        if f:
            rep.add("warning", "tdps", f"Dew point above air temperature (+0.5 K) in {100 * f:.3g} % of the values")
    if {"uas", "vas", "sfcWind"} <= set(ds.data_vars):
        # sfcWind is the mean scalar speed: never below the magnitude of the mean vector
        f = _frac(np.hypot(ds["uas"], ds["vas"]) > ds["sfcWind"] * (1 + 1e-3) + 0.01)
        if f:
            rep.add("warning", "sfcWind", f"Mean speed below the magnitude of the mean vector (uas, vas) in "
                                          f"{100 * f:.3g} % of the values")
    if {"zg", "plev"} <= set(ds.variables) and ds.sizes.get("plev", 0) > 1:
        z = ds["zg"].sortby("plev", ascending=False)           # high pressure first: rising heights
        f = _frac((z.diff("plev") <= 0))
        if f:
            rep.add("error", "zg", f"Geopotential height does not rise as pressure falls in {100 * f:.3g} % "
                                   "of the level pairs")
    if {"ps", "orog"} <= set(ds.data_vars):
        # standard atmosphere +-15 %: a pressure in Pa labelled hPa, or the wrong altitude, shows here
        p_std = 101325.0 * (1.0 - 2.25577e-5 * ds["orog"]) ** 5.25588
        f = _frac(abs(ds["ps"] / p_std - 1) > 0.15)
        if f:
            rep.add("warning", "ps", f"Pressure more than 15 % from the standard atmosphere at orog in "
                                     f"{100 * f:.3g} % of the values")


# ---------------------------------------------------------------------------
# CF metadata added on writing (F11) and removed on reading, so that the dataset
# the adapters, the scaling and the writers handle stays the same.

# global attribute set by an adapter whose product states the reference heights
HEIGHTS_ATTR = "forkairos_reference_heights_m"
SCREEN_LEVEL = ("tas", "tdps", "hurs", "huss")       # at the first height (2 m)
WIND_LEVEL = ("uas", "vas", "sfcWind", "sfcWindDir")  # at the second (10 m)
CF_AUX = ("time_bnds", "lat_bnds", "lon_bnds", "crs", "height_2m", "height_10m", "point_name")


def _time_step(ds: xr.Dataset) -> pd.Timedelta | None:
    res = ds.attrs.get("time_coverage_resolution")
    if isinstance(res, str) and res.startswith("PT") and res.endswith("H"):
        return pd.Timedelta(hours=float(res[2:-1]))
    t = pd.DatetimeIndex(ds["time"].values) if "time" in ds.dims else None
    if t is None or len(t) < 2:
        return None
    return pd.Series(np.diff(t.values)).mode().iloc[0]


def _edges(c: np.ndarray) -> np.ndarray:
    mid = (c[1:] + c[:-1]) / 2.0
    return np.stack([np.r_[c[0] - (mid[0] - c[0]), mid], np.r_[mid, c[-1] + (c[-1] - mid[-1])]], axis=-1)


def cf_encode(ds: xr.Dataset, step: pd.Timedelta | None = None) -> xr.Dataset:
    """Add the CF metadata that the in-memory format leaves implicit, for writing.

    - ``time_bnds``: each value is a mean or a state over the interval ending at its time
      stamp, ``[t - step, t]`` (``step`` if given, else from ``time_coverage_resolution``,
      else the most common spacing);
    - ``lat_bnds``/``lon_bnds`` of a regular (lat, lon) grid, at the midpoints;
    - for a projected (y, x) grid, a ``crs`` grid-mapping variable from the global
      ``crs`` attribute, referenced by every gridded variable;
    - scalar ``height_2m``/``height_10m`` coordinates of the near-surface variables,
      only when the product states those heights (``forkairos_reference_heights_m``);
    - a ``comment`` on rsds/rlds whose history includes a terrain correction: the flux
      is no longer the one through a horizontal plane.
    """
    ds = ds.copy()
    step = step if step is not None else (_time_step(ds) if "time" in ds.dims else None)
    if "time" in ds.dims and step is not None:
        t = ds["time"].values
        ds["time_bnds"] = (("time", "nv"), np.stack([t - pd.Timedelta(step).to_timedelta64(), t], axis=-1))
        ds["time"].attrs["bounds"] = "time_bnds"
    for c in ("lat", "lon"):
        if c in ds.dims and ds[c].ndim == 1 and ds.sizes[c] >= 2:
            ds[f"{c}_bnds"] = ((c, "nv"), _edges(ds[c].values.astype("float64")))
            ds[c].attrs["bounds"] = f"{c}_bnds"
    gridded = [v for v in ds.data_vars if v not in CF_AUX]
    if "x" in ds.dims and "y" in ds.dims and ds.attrs.get("crs"):
        from pyproj import CRS
        crs = CRS.from_user_input(ds.attrs["crs"])
        ds["crs"] = ((), np.int32(0), crs.to_cf())
        for v in gridded:
            if "x" in ds[v].dims:
                ds[v].attrs["grid_mapping"] = "crs"
    heights = str(ds.attrs.get(HEIGHTS_ATTR, "")).split()
    at = {}
    if len(heights) == 2:
        for name, h, members in (("height_2m", heights[0], SCREEN_LEVEL), ("height_10m", heights[1], WIND_LEVEL)):
            present = [v for v in members if v in ds.data_vars]
            if present:
                # a variable, not an xarray coordinate: xarray would list a scalar
                # coordinate in every variable's "coordinates"
                ds[name] = ((), float(h), {"standard_name": "height", "units": "m", "positive": "up",
                                           "long_name": "height above the surface"})
                at.update({v: name for v in present})
    if "point" in ds.dims and "point" in ds.coords and ds["point"].dtype.kind in "OUS":
        # point names as a character array: variable-length strings are not in every
        # CF version nor accepted by the checkers
        names = ds["point"].values.astype(str)
        ds = ds.drop_vars("point").assign_coords(
            point_name=("point", names, {"long_name": "name of the target point"}))
        ds["point_name"].encoding = {"dtype": "S1", "char_dim_name": "name_strlen"}
    for v in gridded:
        aux = [c for c in ds.coords if c not in ds.dims and ds[c].dims
               and set(ds[c].dims) <= set(ds[v].dims)]
        ds[v].encoding["coordinates"] = " ".join(aux + ([at[v]] if v in at else [])) or None
        if ds[v].encoding["coordinates"] is None:
            del ds[v].encoding["coordinates"]
    for v, what in (("rsds", "on the sloped, shaded surface of the target cell"),
                    ("rlds", "reduced by the sky view factor of the target cell")):
        if v in ds.data_vars and "terrain_radiation" in history_categories(ds[v]):
            ds[v].attrs["comment"] = (f"Terrain-corrected: flux {what}, not through a horizontal plane "
                                      f"as the standard_name describes; see {HISTORY_ATTR}.")
    return ds


def cf_decode(ds: xr.Dataset) -> xr.Dataset:
    """Undo :func:`cf_encode`: the dataset as the adapters and the scaling build it."""
    if "point_name" in ds.variables:
        ds = ds.assign_coords(point=("point", ds["point_name"].values.astype(str).astype(object)))
    ds = ds.drop_vars([v for v in CF_AUX if v in ds.variables])
    ds.attrs.pop("forkairos_write_id", None)          # pairs the file with its record only
    for c in ("time", "lat", "lon"):
        if c in ds.coords:
            ds[c].attrs.pop("bounds", None)
    for v in ds.data_vars:
        ds[v].attrs.pop("grid_mapping", None)
        if v in ("rsds", "rlds") and str(ds[v].attrs.get("comment", "")).startswith("Terrain-corrected"):
            ds[v].attrs.pop("comment")
        ds[v].encoding.pop("coordinates", None)
    return ds
