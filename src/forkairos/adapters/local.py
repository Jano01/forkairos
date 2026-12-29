"""Adapter for any local NetCDF, described by a small YAML specification.

The specification states the **true** units of each variable. The units written
in the file are ignored on purpose: products in use carry wrong labels (e.g.
pressure in Pa labelled ``hPa``, SnowDA7 H-17). Each variable can carry a
``note`` that ends up in the provenance record.

Example specification::

    product: HRES-MBCn (Courard 2024)
    dims: {time: datetime, y: ygrid_0, x: xgrid_0}
    coords: {lat: gridlat_0, lon: gridlon_0}
    orog: HGT_P0_L1_GST
    accumulation_label: end        # stamp marks the end of the interval
    variables:
      tas: {source: t, units: degC}
      pr:  {source: p, units: mm/hr}
      ps:  {source: press, units: Pa, note: "labelled hPa in the file; values are Pa"}

Built-in specifications live in ``forkairos/products/`` and can be named
without the extension: ``spec="hres_mbcn_courard"``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path
from typing import Any

import pandas as pd
import xarray as xr
import yaml

from forkairos import schema
from forkairos.adapters import base
from forkairos.domain import Domain
from forkairos.provenance import Provenance
from forkairos.units import to_canonical


@dataclass
class VarSpec:
    source: str
    units: str
    interval_s: float | None = None
    note: str | None = None
    history: list[str] = field(default_factory=list)   # processing before forkairos, "category: detail"


@dataclass
class LocalSpec:
    product: str
    dims: dict[str, str]                       # time, and lat/lon or y/x
    variables: dict[str, VarSpec]
    coords: dict[str, str] = field(default_factory=dict)   # 2D lat/lon names, if any
    orog: str | None = None
    orog_file: str | None = None               # separate file holding orog, if needed
    accumulation_label: str = "end"            # "end" or "start"
    notes: list[str] = field(default_factory=list)
    reference: str | None = None

    @classmethod
    def load(cls, spec: str | Path | dict) -> "LocalSpec":
        if isinstance(spec, dict):
            raw = spec
        else:
            path = Path(spec)
            if not path.suffix and not path.exists():
                path = Path(str(resources.files("forkairos.products") / f"{spec}.yaml"))
            raw = yaml.safe_load(path.read_text(encoding="utf-8"))
        raw = dict(raw)
        raw["variables"] = {k: VarSpec(**v) for k, v in raw["variables"].items()}
        if raw.get("accumulation_label", "end") not in ("end", "start"):
            raise ValueError("accumulation_label must be 'end' or 'start'")
        for name, vs in raw["variables"].items():
            for step in vs.history:
                cat = step.split(":", 1)[0].strip()
                if cat not in schema.HISTORY_CATEGORIES:
                    raise ValueError(f"{name}: history step {step!r}: category must be one of "
                                     f"{schema.HISTORY_CATEGORIES}")
        return cls(**raw)


_ACCUMULATED = {"pr", "prsn", "rsds", "rlds"}


def fetch(path: str | Path, spec: str | Path | dict | LocalSpec, domain: Domain | None = None,
          start: str | None = None, end: str | None = None,
          variables: list[str] | None = None, pad_cells: int = 1) -> base.Fetched:
    """Read a local NetCDF into the intermediate format.

    Parameters
    ----------
    path      : the product file.
    spec      : specification (path, built-in name, dict or :class:`LocalSpec`).
    domain    : crop to this domain (all cells if None).
    start/end : period; dates are whole days of intervals (see ``base.period_bounds``),
                full time stamps are inclusive stamps.
    variables : canonical variables to keep (all in the spec if None); ``orog`` always.
    """
    spec = spec if isinstance(spec, LocalSpec) else LocalSpec.load(spec)
    path = Path(path)
    raw = xr.open_dataset(path, decode_times=True)

    tdim = spec.dims["time"]
    raw_times = raw[tdim].values
    sources = [v.source for v in spec.variables.values()]
    keep = sources + [c for c in (spec.orog, spec.coords.get("lat"), spec.coords.get("lon")) if c]
    ds = raw[[v for v in keep if v in raw.variables and v not in raw.dims]]
    ds = ds.rename({tdim: "time"})

    # Grid: 2D regular -> 1D lat/lon; otherwise rename the 1D dims
    if "y" in spec.dims:
        ds = base.regular_latlon(ds, spec.coords["lat"], spec.coords["lon"], spec.dims["y"], spec.dims["x"])
    else:
        ds = ds.rename({spec.dims["lat"]: "lat", spec.dims["lon"]: "lon"})
    ds = base.normalise_lon(ds)

    if domain is not None:
        ds = base.select_domain(ds, domain, pad_cells=pad_cells)
    # The period is selected after the accumulated variables are on end-of-interval
    # stamps (below), so a start-labelled file loses no interval at the edges.
    if start or end:
        lo, hi, _ = base.period_bounds(start, end)
        lead = _step(raw_times) if spec.accumulation_label == "start" else pd.Timedelta(0)
        ds = ds.sel(time=slice(lo - lead if lo is not None else None, hi))
        if ds.sizes["time"] == 0:
            raise ValueError(f"No time steps between {start} and {end} in {path.name}")

    out = xr.Dataset(coords={"time": ds["time"], "lat": ds["lat"], "lon": ds["lon"]})
    prov = Provenance(product=spec.product)
    prov.add_input(path=path)
    prov.config = {"adapter": "local", "conventions": {**base.CONVENTIONS["local"],
                                                       "accumulations": f"labelled at the {spec.accumulation_label} "
                                                                        "of the interval (specification)"},
                   "spec": _spec_dict(spec), "start": start, "end": end,
                   "domain": repr(domain) if domain else None, "pad_cells": pad_cells}
    prov.notes.extend(spec.notes)

    for name, vs in spec.variables.items():
        da = ds[vs.source].astype("float64")
        declared = str(ds[vs.source].attrs.get("units", "")).strip()
        if declared and declared != vs.units:
            prov.notes.append(f"{name} ({vs.source}): the file says units {declared!r}; the specification "
                              f"says {vs.units!r}, which is used" + ("" if vs.note else " (no reason given in the spec)"))
        interval = vs.interval_s
        if name in _ACCUMULATED and interval is None and vs.units in ("m", "mm", "kg m-2", "J m-2"):
            raise ValueError(f"{name}: units {vs.units!r} are accumulated; set interval_s in the spec")
        out[name] = _no_attrs(to_canonical(da, vs.units, interval_s=interval))
        if vs.note:
            prov.notes.append(f"{name} ({vs.source}): {vs.note}")

    if spec.orog:
        out["orog"] = base.static_from_time(ds[spec.orog]).astype("float64")
    elif spec.orog_file:
        orog = xr.open_dataarray(spec.orog_file)
        out["orog"] = orog.interp_like(out[["lat", "lon"]], method="nearest")

    if spec.accumulation_label == "start":
        # the value stamped t covers (t, t + step]: it moves to the stamp t + step
        for name in _ACCUMULATED & set(out.data_vars):
            out[name] = out[name].shift(time=1)
        out = out.isel(time=slice(1, None))
        prov.notes.append("Accumulated variables moved one step later, to end-of-interval time stamps")
    if start or end:
        out = base.select_period(out, start, end)
        if out.sizes["time"] == 0:
            raise ValueError(f"No time steps between {start} and {end} in {path.name}")
    out = base.require_period(out, start, end, _step(raw_times), what=path.name)

    out = base.clip_small_negatives(out, prov)
    out = base.complete_derived(out)
    out = base.keep_canonical(out, variables)
    for name, vs in spec.variables.items():
        if name in out:                   # what was done to the variable before this file
            out[name] = schema.with_history(out[name], "native", *vs.history, base=xr.DataArray())
    out = base.order_dims(out)
    out = schema.finalize(out, product=spec.product, source_file=path.name,
                          **({"references": spec.reference} if spec.reference else {}))
    raw.close()
    return base.Fetched(out, prov)


def _step(times) -> pd.Timedelta:
    """Nominal step of the file: the most common difference between its stamps."""
    t = pd.DatetimeIndex(times)
    if len(t) < 2:
        raise ValueError("The file has fewer than 2 time steps: its time step is unknown")
    return pd.Series(t[1:] - t[:-1]).mode().iloc[0]


def _no_attrs(da: xr.DataArray) -> xr.DataArray:
    da = da.copy()
    da.attrs = {}
    return da


def _spec_dict(spec: LocalSpec) -> dict[str, Any]:
    from dataclasses import asdict
    return asdict(spec)
