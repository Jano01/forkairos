"""Writer for MuSA (FSM2 and the other MuSA models), checked against MuSA v2.5.1.

What MuSA expects (``config.py``, ``modules/fsm_tools.py``, ``internal_fns.py``):

- variables ``SW``, ``LW`` (W m-2), ``PRECC`` (kg m-2 s-1), ``TEMP`` (K), ``RH`` (%),
  ``UA`` (m s-1) and optionally ``PRESS`` (Pa; else ``"from_DEM"`` in the config);
  those are forkairos canonical units, so nothing is converted;
- dimensions ``(time, northing, easting)``, read by index;
- **every** ``*.nc`` file of the forcing folder is read, sorted by name, and
  concatenated in time; the total must match ``date_ini``..``date_end`` exactly.
  So files are split by period with ISO dates in the name, and the folder must
  hold nothing else (the DEM goes elsewhere).

Time stamps are written as they are in forkairos (end of the averaging
interval). Checked against MuSA v2.5.1 and its FSM2 (22-dec-2026): MuSA ignores
the NetCDF time and labels row i as ``date_ini + i*dt``; FSM2 applies each row
over one step and outputs the state with the row's label, i.e. the state at the
end of the interval the fluxes average. With SWPART=0 (fixed in MuSA's
``compil_base.sh``) FSM2 does not use the clock at all. So no shift is needed;
``date_ini`` must be the first forkairos time stamp (e.g. 01:00 for a run from
00:00), which the writer reports.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import schema
from forkairos.io import atomic_target
from forkairos.provenance import WRITE_ID_ATTR, Provenance, md5, new_write_id

NAMES = {"rsds": "SW", "rlds": "LW", "pr": "PRECC", "tas": "TEMP", "hurs": "RH", "sfcWind": "UA", "ps": "PRESS"}
REQUIRED = ("rsds", "rlds", "pr", "tas", "hurs", "sfcWind")
LONG_NAMES = {"SW": "Incoming shortwave radiation", "LW": "Incoming longwave radiation",
              "PRECC": "Precipitation rate", "TEMP": "Air temperature", "RH": "Relative humidity",
              "UA": "Wind speed", "PRESS": "Surface air pressure"}


def _crs_var(crs: str) -> xr.DataArray:
    from pyproj import CRS
    c = CRS.from_user_input(crs)
    return xr.DataArray(np.int32(0), attrs={"crs_wkt": c.to_wkt(), "spatial_ref": c.to_wkt(),
                                            **c.to_cf()})


def write(ds: xr.Dataset, out_dir: str | Path, provenance: Provenance, prefix: str = "forcing",
          freq: str = "MS", dem_path: str | Path | None = None, dtype: str = "float32",
          overwrite: bool = False) -> list[Path]:
    """Write ``ds`` (projected grid, dims time/y/x) as MuSA forcing files in ``out_dir``.

    Parameters
    ----------
    freq     : one file per period (``"D"`` daily as in the MuSA example, ``"MS"`` monthly).
    dem_path : also write the target altitude as MuSA's DEM file (variable ``DEM``);
               must be outside ``out_dir``.
    overwrite: allow replacing files in a folder that already has ``*.nc``.
    """
    rep = schema.validate(ds, require=REQUIRED)
    rep.raise_if_errors()
    if not {"y", "x"} <= set(ds.dims):
        raise ValueError("MuSA needs a projected grid (dims y, x): scale to a grid Target first")
    crs = ds.attrs.get("crs")
    if not crs:
        raise ValueError("The dataset has no 'crs' attribute")

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    existing = sorted(out_dir.glob("*.nc"))
    if existing and not overwrite:
        raise FileExistsError(f"{out_dir} already has {len(existing)} .nc files; MuSA would read them all "
                              "as forcing. Use an empty folder or overwrite=True")
    for f in existing:
        f.unlink()
    if dem_path is not None and Path(dem_path).resolve().parent == out_dir.resolve():
        raise ValueError("dem_path must not be inside the forcing folder (MuSA reads every .nc there)")

    present = {k: v for k, v in NAMES.items() if k in ds}
    out = ds[list(present)].rename(present).rename({"y": "northing", "x": "easting"})
    out = out.drop_vars([c for c in out.coords if c not in ("time", "northing", "easting")])
    out["northing"].attrs = {"units": "meter", "long_name": "northing"}
    out["easting"].attrs = {"units": "meter", "long_name": "easting"}
    for v in out.data_vars:
        units = ds[_inverse(v)].attrs["units"]
        out[v].attrs = {"units": units, "long_name": LONG_NAMES[v], "grid_mapping": "crs"}
    out["crs"] = _crs_var(crs)
    wid = new_write_id()
    out.attrs = {"Conventions": "CF-1.8", "created_by": "forkairos", "product": ds.attrs.get("product", ""),
                 WRITE_ID_ATTR: wid}

    encoding = {v: {"dtype": dtype, "zlib": True, "complevel": 4} for v in present.values()}
    encoding["time"] = {"units": "seconds since 1970-01-01 00:00:00", "calendar": "standard", "dtype": "float64"}

    times = pd.DatetimeIndex(out["time"].values)
    step = times[1] - times[0] if len(times) > 1 else pd.Timedelta(hours=1)
    # split by the start of each interval: the step stamped D+1 00:00 belongs to day D
    periods = (times - step).to_period({"MS": "M", "D": "D"}.get(freq, freq))
    files = []
    for per in pd.unique(periods):
        part = out.isel(time=np.where(periods == per)[0])
        stamp = (pd.Timestamp(part["time"].values[0]) - step).strftime("%Y-%m-%d")
        path = out_dir / f"{prefix}_{stamp}.nc"
        with atomic_target(path) as tmp:
            part.to_netcdf(tmp, encoding=encoding, unlimited_dims=["time"])
        files.append(path)

    if dem_path is not None:
        dem = ds["orog"].rename({"y": "northing", "x": "easting"}).rename("DEM")
        dem = dem.drop_vars([c for c in dem.coords if c not in ("northing", "easting")])
        dem.attrs = {"units": "m", "long_name": "Altitude", "grid_mapping": "crs"}
        dem_ds = dem.to_dataset()
        dem_ds["crs"] = _crs_var(crs)
        dem_ds.attrs[WRITE_ID_ATTR] = wid
        with atomic_target(dem_path) as tmp:
            dem_ds.to_netcdf(tmp)

    provenance.config = {**provenance.config, "writer": {
        "format": "musa", "freq": freq, "prefix": prefix, "dtype": dtype,
        "variables": present, "press": "PRESS" if "ps" in ds else "from_DEM (not in dataset)",
        "dem_path": str(dem_path) if dem_path else None,
        "date_ini": times[0].strftime("%Y-%m-%d %H:%M"), "date_end": times[-1].strftime("%Y-%m-%d %H:%M"),
        "files": [{"path": f.name, "md5": md5(f)} for f in files],
    }}
    dt = int((times[1] - times[0]).total_seconds()) if len(times) > 1 else 3600
    provenance.notes.append("MuSA config: date_ini/date_end must equal the writer's date_ini/date_end, "
                            f"and dt = {dt}")
    # <folder>.json, outside the folder (MuSA reads every .nc in it); written last: it lists the
    # files of this export with their checksums, so a partial or mixed folder is detected (check)
    provenance.write(out_dir, write_id=wid, extra_files=[dem_path] if dem_path is not None else [])
    return files


def check(out_dir: str | Path, full: bool = False) -> None:
    """Raise :class:`forkairos.provenance.ProvenanceMismatch` unless the folder holds exactly the
    files of one export, as its record ``<folder>.json`` lists them (``full``: checksums too)."""
    from forkairos.provenance import require
    require(out_dir, full=full)


def write_mask(inside: xr.DataArray, path: str | Path, crs: str) -> Path:
    """Write MuSA's mask file: variable ``mask`` on (northing, easting), 1 where MuSA
    runs and NaN elsewhere (MuSA v2.5.1 ``internal_fns.obs_array``: NaN is out of the
    area of interest; ``mask == 1`` is active). ``inside``: boolean on (y, x)."""
    m = xr.where(inside, 1.0, np.nan).rename({"y": "northing", "x": "easting"}).rename("mask")
    m = m.drop_vars([c for c in m.coords if c not in ("northing", "easting")])
    m.attrs = {"long_name": "Cells simulated by MuSA (1) or not (NaN)", "grid_mapping": "crs"}
    out = m.to_dataset()
    out["crs"] = _crs_var(crs)
    with atomic_target(path) as tmp:
        out.to_netcdf(tmp)
    return Path(path)


def _inverse(musa_name: str) -> str:
    return next(k for k, v in NAMES.items() if v == musa_name)
