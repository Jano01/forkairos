"""Open a forkairos NetCDF lazily and describe what each variable is.

Nothing is loaded when a file is opened: a field is read later, one instant or one block
of time steps at a time (:mod:`forkairos.viz.stats`), so a multi-year file is never held in
memory. The file is opened read-only and never written.

Formats recognised (by their own markers, never by guessing from a variable name alone):

- forkairos intermediate format (``forkairos_format``): canonical names and units;
  ``cell_methods: time: mean`` marks a mean over the interval that **ends** at the stamp;
- CHM forcing written by :mod:`forkairos.writers.chm` (``title = "CHM forcing (forkairos)"``):
  its names are mapped back to the canonical ones and its units read as written (``t`` in
  °C, ``p`` in mm per step). Its time stamps are those of the intermediate file;
- MuSA forcing (:mod:`forkairos.writers.musa`: ``created_by = forkairos``, dims
  northing/easting): canonical units, stamps at the end of the interval;
- CR2MET reference (daily values labelled with their day, native units);
- any other CF file on a lat/lon grid, as it is (nature from ``cell_methods``, or state).
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
import xarray as xr

# nature of a variable, which decides the statistics it admits and its time convention:
#   state     value at the stamp (cell_methods time: point)
#   mean      mean over the interval ending at the stamp, not accumulable (radiation)
#   flux      rate over the interval ending at the stamp, accumulable (kg m-2 s-1 -> mm)
#   amount    amount over the interval ending at the stamp, accumulable (mm per step)
#   direction angle (degrees, from which it blows): only a circular mean
#   static    no time dimension (orog)
NATURES = ("state", "mean", "flux", "amount", "direction", "static")
INTERVAL = ("mean", "flux", "amount")
STATS = {
    "state": ("mean", "min", "max", "std"),
    "mean": ("mean", "min", "max", "std"),
    "flux": ("sum", "mean", "max", "min", "std"),
    "amount": ("sum", "mean", "max", "min", "std"),
    "direction": ("circmean",),
    "static": (),
}

_K = (lambda x: x - 273.15, "°C")
_PA = (lambda x: x / 100.0, "hPa")
_ID = None

# canonical name -> (nature, conversion from canonical units to display units, display units)
CANONICAL = {
    "tas": ("state", *_K), "tdps": ("state", *_K), "ta": ("state", *_K),
    "hurs": ("state", None, "%"), "hur": ("state", None, "%"), "huss": ("state", lambda x: x * 1000.0, "g kg-1"),
    "ps": ("state", *_PA), "psl": ("state", *_PA),
    "uas": ("state", None, "m s-1"), "vas": ("state", None, "m s-1"), "sfcWind": ("state", None, "m s-1"),
    "sfcWindDir": ("direction", None, "°"),
    "pr": ("flux", None, "mm h-1"), "prsn": ("flux", None, "mm h-1"),
    "rsds": ("mean", None, "W m-2"), "rlds": ("mean", None, "W m-2"),
    "clt": ("state", None, "%"), "zg": ("state", None, "m"),
    "orog": ("static", None, "m"), "tas_lapse_rate": ("state", lambda x: x * 1000.0, "K km-1"),
}

# CHM forcing names (forkairos.writers.chm.VARS) -> canonical, nature, conversion, display units
CHM = {
    "t": ("tas", "state", None, "°C"),
    "rh": ("hurs", "state", None, "%"),
    "p": ("pr", "amount", None, "mm h-1"),
    "u": ("sfcWind", "state", None, "m s-1"),
    "vw_dir": ("sfcWindDir", "direction", None, "°"),
    "press": ("ps", "state", lambda x: x / 100.0, "hPa"),
    "Qsi": ("rsds", "mean", None, "W m-2"),
    "Qli": ("rlds", "mean", None, "W m-2"),
    "t_lapse_rate": ("tas_lapse_rate", "state", lambda x: x * 1000.0, "K km-1"),
    "z": ("orog", "static", None, "m"),
}
MUSA = {"SW": "rsds", "LW": "rlds", "PRECC": "pr", "TEMP": "tas", "RH": "hurs", "UA": "sfcWind", "PRESS": "ps"}
CR2MET = {"pr": ("amount", "mm d-1"), "tmin": ("state", "°C"), "tmax": ("state", "°C"),
          "tmean": ("state", "°C"), "et0": ("amount", "mm d-1"), "sf": ("amount", "mm d-1")}
AUX = {"time_bnds", "lat_bnds", "lon_bnds", "crs", "height_2m", "height_10m", "nv"}
UTC_PRODUCTS = ("WRF-SAAG", "ERA5", "ECMWF", "IFS", "Open-Meteo")


@dataclass(frozen=True)
class VarInfo:
    """A variable of a file: its name there, its canonical name, nature and display units."""
    name: str
    canonical: str
    nature: str
    units: str                                   # display units of one value
    convert: Callable | None = None              # file units -> display units
    sum_units: str | None = None                 # units of an accumulation, if it admits one

    @property
    def stats(self) -> tuple[str, ...]:
        return STATS[self.nature]

    @property
    def interval(self) -> bool:
        """The value covers the interval that ends at its stamp (not an instant)."""
        return self.nature in INTERVAL


@dataclass
class Source:
    """A forkairos file opened lazily (never written)."""
    path: Path
    ds: xr.Dataset
    kind: str                                    # intermediate | chm | musa | cr2met | netcdf
    grid: str                                    # projected | latlon
    crs: str                                     # of the grid axes
    xdim: str
    ydim: str
    variables: dict[str, VarInfo]
    product: str = ""
    doi: str = ""
    provenance: dict = field(default_factory=dict)
    provenance_problems: list[str] = field(default_factory=list)
    write_id: str | None = None

    # -- time
    @property
    def times(self) -> pd.DatetimeIndex | None:
        return self.ds.indexes["time"] if "time" in self.ds.dims else None

    @property
    def step(self) -> pd.Timedelta | None:
        t = self.times
        if t is None or len(t) < 2:
            return pd.Timedelta("1D") if self.kind == "cr2met" else None
        return pd.Timedelta(pd.Series(t).diff().median())

    @property
    def time_zone(self) -> str:
        return "UTC" if any(p in self.product for p in UTC_PRODUCTS) else ""

    @property
    def daily_labels(self) -> bool:
        """Values labelled with their day (CR2MET), not the end of an interval."""
        return self.kind == "cr2met"

    # -- grid
    def axes(self) -> tuple[np.ndarray, np.ndarray]:
        """The 1D axes (x, y) of the grid, in ``crs`` units, as in the file (not sorted)."""
        return (np.asarray(self.ds[self.xdim].values, "f8"), np.asarray(self.ds[self.ydim].values, "f8"))

    @property
    def resolution(self) -> str:
        x, y = self.axes()
        dx = float(np.median(np.abs(np.diff(x)))) if x.size > 1 else float("nan")
        dy = float(np.median(np.abs(np.diff(y)))) if y.size > 1 else float("nan")
        if self.grid == "projected":
            d = dx / 1000.0
            return f"{d:.3g} km" if abs(dx - dy) < 1e-6 * max(dx, 1) else f"{dx / 1000:.3g} × {dy / 1000:.3g} km"
        return f"{dx:.4g}°" if abs(dx - dy) < 1e-9 else f"{dx:.4g}° × {dy:.4g}°"

    @property
    def grid_label(self) -> str:
        if self.grid == "projected":
            from pyproj import CRS
            try:
                name = CRS.from_user_input(self.crs).to_cf().get("grid_mapping_name", "")
            except Exception:
                name = ""
            name = {"lambert_conformal_conic": "Lambert", "transverse_mercator": "UTM"}.get(name, name or "proyectada")
            return f"{self.resolution} {name}"
        return f"{self.resolution} lat/lon"

    def shape(self) -> tuple[int, int]:
        return self.ds.sizes[self.ydim], self.ds.sizes[self.xdim]

    def close(self) -> None:
        self.ds.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def _doi(text: str) -> str:
    import re
    m = re.search(r"doi:\s*(10\.\S+?)[);,\s]", text + " ")
    return m.group(1) if m else ""


def _info_from_attrs(name: str, da: xr.DataArray) -> VarInfo:
    """A variable of the intermediate format or of a generic CF file."""
    if "time" not in da.dims:
        nature, conv, units = "static", None, da.attrs.get("units", "")
        if name in CANONICAL:
            _, conv, units = CANONICAL[name]
        return VarInfo(name, name, nature, units, conv)
    if name in CANONICAL:
        nature, conv, units = CANONICAL[name]
    else:
        cm = str(da.attrs.get("cell_methods", ""))
        nature = "mean" if "time: mean" in cm else ("amount" if "time: sum" in cm else "state")
        conv, units = None, da.attrs.get("units", "")
    if nature == "flux":
        # kg m-2 s-1 -> mm h-1 for one value; the sum over an interval is in mm
        return VarInfo(name, name, nature, "mm h-1", lambda x: x * 3600.0, "mm")
    return VarInfo(name, name, nature, units, conv)


def _chm(ds: xr.Dataset) -> tuple[xr.Dataset, dict[str, VarInfo]]:
    ds = ds.rename({"latitude": "lat", "longitude": "lon"})
    out = {}
    for v in ds.data_vars:
        if v in CHM:
            canon, nature, conv, units = CHM[v]
            if "time" not in ds[v].dims:
                nature = "static"
            out[v] = VarInfo(v, canon, nature, units, conv, "mm" if nature == "amount" else None)
    return ds, out


def _as_amount_rate(info: VarInfo, step: pd.Timedelta | None) -> VarInfo:
    """An amount per step shown as a rate (mm h-1), summed as the amount (mm)."""
    if info.nature != "amount" or step is None:
        return info
    hours = step.total_seconds() / 3600.0
    return VarInfo(info.name, info.canonical, "amount", "mm h-1", lambda x: x / hours, "mm")


def open_source(path: str | Path) -> Source:
    """Open ``path`` lazily and recognise its format. Read-only."""
    path = Path(path)
    ds = xr.open_dataset(path)
    attrs = ds.attrs
    product = str(attrs.get("product", "")) or str(attrs.get("title", ""))
    kind = "netcdf"
    if attrs.get("title") == "CHM forcing (forkairos)" or ({"latitude", "longitude"} <= set(ds.dims)
                                                          and {"t", "rh", "p"} <= set(ds.data_vars)):
        kind = "chm"
        ds, variables = _chm(ds)
    elif attrs.get("created_by") == "forkairos" and {"northing", "easting"} <= set(ds.dims):
        kind = "musa"
        variables = {}
        for v in ds.data_vars:
            if v in MUSA:
                base = _info_from_attrs(MUSA[v], ds[v])
                variables[v] = VarInfo(v, MUSA[v], base.nature, base.units, base.convert, base.sum_units)
    elif product.startswith("CR2MET"):
        kind = "cr2met"
        variables = {v: VarInfo(v, v, *CR2MET.get(v, ("state", ds[v].attrs.get("units", ""))),
                                None, "mm" if CR2MET.get(v, ("state",))[0] == "amount" else None)
                     for v in ds.data_vars if v not in AUX and "time" in ds[v].dims}
    else:
        if "forkairos_format" in attrs:
            kind = "intermediate"
        variables = {v: _info_from_attrs(v, ds[v]) for v in ds.data_vars if v not in AUX
                     and ds[v].ndim >= 2}

    if {"y", "x"} <= set(ds.dims) and attrs.get("crs"):
        grid, crs, xdim, ydim = "projected", str(attrs["crs"]), "x", "y"
    elif {"northing", "easting"} <= set(ds.dims):
        crs = str(ds["crs"].attrs.get("crs_wkt") or ds["crs"].attrs.get("spatial_ref") or attrs.get("crs", ""))
        grid, xdim, ydim = "projected", "easting", "northing"
    elif {"lat", "lon"} <= set(ds.dims):
        grid, crs, xdim, ydim = "latlon", "EPSG:4326", "lon", "lat"
    else:
        ds.close()
        raise ValueError(f"{path.name}: no grid recognised (dims y/x with a crs, northing/easting, or lat/lon)")

    src = Source(path, ds, kind, grid, crs, xdim, ydim, {}, product, _doi(product + " " + str(attrs.get("source", ""))))
    step = src.step
    src.variables = {k: _as_amount_rate(v, step) for k, v in variables.items()}
    src.write_id = attrs.get("forkairos_write_id")

    from forkairos import provenance
    meta = provenance.record_path(path)
    try:
        src.provenance = json.loads(meta.read_text(encoding="utf-8")) if meta.exists() else {}
    except ValueError:
        src.provenance = {}
    try:
        src.provenance_problems = provenance.check(path)
    except Exception as exc:                      # a file forkairos did not write
        src.provenance_problems = [str(exc)]
    return src
