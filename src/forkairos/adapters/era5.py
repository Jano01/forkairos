"""ERA5 hourly single levels (Copernicus CDS), into the intermediate format.

Two halves, so the conversion can be tested without network:

- :func:`plan` and :func:`download` build and run the CDS requests: one per
  variable and month, for **exactly** the requested days (v0.1 asked for the
  cartesian product of years x months x days), with a cache name that includes
  the area (v0.1 reused another basin's file). The area is snapped outwards to
  the 0.25 degree grid. The cell altitude comes from the invariant geopotential.
- :func:`from_files` converts downloaded NetCDF files.

Assumptions (CDS documentation for ERA5 hourly single levels; to keep checked):
accumulated variables (``tp``, ``sf``, ``ssrd``, ``strd``) are sums over the
hour ending at ``valid_time``. ERA5-Land is different (accumulated since
00 UTC) and is **not** handled here.
"""
from __future__ import annotations

import math
import zipfile
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import xarray as xr

from forkairos import schema
from forkairos.adapters import base
from forkairos.domain import Domain
from forkairos.provenance import Provenance
from forkairos.units import to_canonical

DATASET = "reanalysis-era5-single-levels"
DATASET_PLEV = "reanalysis-era5-pressure-levels"
# pressure-level canonical -> (CDS request name, short name in the NetCDF)
PLEV_VARIABLES = {"ta": ("temperature", "t"), "hur": ("relative_humidity", "r"), "zg": ("geopotential", "z")}
GRID = 0.25
G0 = 9.80665  # m s-2, to turn geopotential into altitude

# canonical -> (CDS request name, short name in the NetCDF, units, accumulated)
VARIABLES = {
    "tas":  ("2m_temperature", "t2m", "K", False),
    "tdps": ("2m_dewpoint_temperature", "d2m", "K", False),
    "pr":   ("total_precipitation", "tp", "m", True),
    "prsn": ("snowfall", "sf", "m", True),
    "rsds": ("surface_solar_radiation_downwards", "ssrd", "J m-2", True),
    "rlds": ("surface_thermal_radiation_downwards", "strd", "J m-2", True),
    "uas":  ("10m_u_component_of_wind", "u10", "m s-1", False),
    "vas":  ("10m_v_component_of_wind", "v10", "m s-1", False),
    "ps":   ("surface_pressure", "sp", "Pa", False),
    "clt":  ("total_cloud_cover", "tcc", "1", False),
}
# Downloaded by default: what a snow model needs (hurs and wind speed are derived).
DEFAULT = ["tas", "tdps", "pr", "rsds", "rlds", "uas", "vas", "ps"]


@dataclass
class Request:
    variable: str          # canonical name, or "orog" for the invariant
    body: dict
    target: Path
    dataset: str = DATASET


def snapped_area(domain: Domain) -> list[float]:
    """CDS area [N, W, S, E], snapped outwards to the 0.25 degree grid."""
    w, s, e, n = domain.bbox
    return [math.ceil(n / GRID) * GRID, math.floor(w / GRID) * GRID,
            math.floor(s / GRID) * GRID, math.ceil(e / GRID) * GRID]


def _area_tag(area: list[float]) -> str:
    return "_".join(f"{v:+08.2f}" for v in area)


def plan(domain: Domain, start: str, end: str, variables: list[str] | None = None,
         cache_dir: str | Path = ".cache_era5", pressure_levels: list[int] | None = None) -> list[Request]:
    """CDS requests (one per variable and month) plus one for the invariant altitude.

    ``pressure_levels`` (hPa) adds monthly requests of temperature, relative humidity
    and geopotential on those levels (dataset ``reanalysis-era5-pressure-levels``).
    """
    variables = variables or DEFAULT
    unknown = [v for v in variables if v not in VARIABLES]
    if unknown:
        raise KeyError(f"Not available from ERA5 here: {unknown}. Available: {sorted(VARIABLES)}")
    cache = Path(cache_dir)
    area = snapped_area(domain)
    tag = _area_tag(area)
    days = pd.date_range(start, end, freq="D")
    if days.empty:
        raise ValueError(f"Empty period {start}..{end}")

    reqs = []
    for (year, month), group in days.to_series().groupby([days.year, days.month]):
        for v in variables:
            cds_name = VARIABLES[v][0]
            body = {
                "product_type": ["reanalysis"],
                "variable": [cds_name],
                "year": [f"{year}"],
                "month": [f"{month:02d}"],
                "day": [f"{d.day:02d}" for d in group],
                "time": [f"{h:02d}:00" for h in range(24)],
                "area": area,
                "data_format": "netcdf",
                "download_format": "unarchived",
            }
            first, last = group.iloc[0].day, group.iloc[-1].day
            name = f"era5_{v}_{year}-{month:02d}-{first:02d}-{last:02d}_{tag}.nc"
            reqs.append(Request(v, body, cache / name))
        if pressure_levels:
            levels = sorted({int(x) for x in pressure_levels}, reverse=True)
            lvtag = "-".join(str(x) for x in levels)
            for v, (cds_name, _) in PLEV_VARIABLES.items():
                body = {
                    "product_type": ["reanalysis"], "variable": [cds_name],
                    "pressure_level": [str(x) for x in levels],
                    "year": [f"{year}"], "month": [f"{month:02d}"],
                    "day": [f"{d.day:02d}" for d in group],
                    "time": [f"{h:02d}:00" for h in range(24)],
                    "area": area, "data_format": "netcdf", "download_format": "unarchived",
                }
                first, last = group.iloc[0].day, group.iloc[-1].day
                name = f"era5plev_{v}_{lvtag}_{year}-{month:02d}-{first:02d}-{last:02d}_{tag}.nc"
                reqs.append(Request(v, body, cache / name, DATASET_PLEV))
    reqs.append(Request("orog", {
        "product_type": ["reanalysis"], "variable": ["geopotential"],
        "year": ["2000"], "month": ["01"], "day": ["01"], "time": ["00:00"],
        "area": area, "data_format": "netcdf", "download_format": "unarchived",
    }, cache / f"era5_orog_{tag}.nc"))
    return reqs


def download(requests: list[Request], client=None) -> list[Path]:
    """Run the requests that are not cached yet. Needs ``cdsapi`` and a ``~/.cdsapirc``."""
    todo = [r for r in requests if not r.target.exists()]
    if todo and client is None:
        import cdsapi  # optional dependency: pip install "forkairos[era5]"
        client = cdsapi.Client()
    for r in todo:
        r.target.parent.mkdir(parents=True, exist_ok=True)
        tmp = r.target.with_suffix(".part")
        client.retrieve(r.dataset, r.body, str(tmp))
        if zipfile.is_zipfile(tmp):  # the CDS may still answer with a zip
            with zipfile.ZipFile(tmp) as z:
                member = next(n for n in z.namelist() if n.endswith(".nc"))
                with z.open(member) as src, open(r.target, "wb") as dst:
                    dst.write(src.read())
            tmp.unlink()
        else:
            tmp.replace(r.target)
    return [r.target for r in requests]


def _open(path: Path) -> xr.Dataset:
    ds = xr.open_dataset(path)
    ren = {k: v for k, v in {"valid_time": "time", "latitude": "lat", "longitude": "lon",
                             "pressure_level": "plev"}.items() if k in ds.variables}
    ds = ds.rename(ren)
    return ds.drop_vars([c for c in ("number", "expver") if c in ds.variables])


def from_files(requests: list[Request], domain: Domain | None = None,
               start: str | None = None, end: str | None = None, pad_cells: int = 0) -> base.Fetched:
    """Build the intermediate dataset from downloaded files (see :func:`plan`)."""
    prov = Provenance(product="ERA5 hourly single levels (Copernicus CDS)")
    prov.config = {"adapter": "era5", "dataset": DATASET, "start": start, "end": end,
                   "domain": repr(domain) if domain else None}
    prov.notes.append("Accumulations assumed to cover the hour ending at the time stamp")

    by_var: dict[str, list[xr.Dataset]] = {}
    orog = None
    for r in requests:
        prov.add_input(path=r.target)
        ds = _open(r.target)
        if r.variable == "orog":
            z = ds["z"].squeeze(drop=True)
            orog = (z / G0).drop_vars([c for c in z.coords if c not in ("lat", "lon")])
        else:
            by_var.setdefault(r.variable, []).append(ds)
    if orog is None:
        raise ValueError("The invariant geopotential file (orog) is missing from the requests")

    out = xr.Dataset()
    for v in [k for k in by_var if k in PLEV_VARIABLES]:
        da = xr.concat([p[PLEV_VARIABLES[v][1]] for p in by_var.pop(v)], dim="time").sortby("time")
        da = da.drop_duplicates("time").astype("float64")
        da = da.assign_coords(plev=da["plev"].astype("float64") * 100.0)   # hPa -> Pa
        da = da / G0 if v == "zg" else da                                # geopotential -> height
        da.attrs = {}
        out[v] = da.sortby("plev", ascending=False)
    if "plev" in out.coords:
        out["plev"].attrs = {"standard_name": "air_pressure", "units": "Pa"}
        prov.notes.append("Pressure levels from reanalysis-era5-pressure-levels (ta, hur, zg)")
    for v, parts in by_var.items():
        _, short, units, accumulated = VARIABLES[v]
        da = xr.concat([p[short] for p in parts], dim="time").sortby("time")
        da = da.drop_duplicates("time").astype("float64")
        conv = to_canonical(da, units, interval_s=3600.0 if accumulated else None)
        conv.attrs = {}
        out[v] = conv
    out["orog"] = orog.astype("float64")
    out = base.normalise_lon(out)

    if start or end:
        stop = pd.Timestamp(end) + pd.Timedelta(hours=23) if end and len(end) <= 10 else end
        out = out.sel(time=slice(start, stop))
    if domain is not None:
        out = base.select_domain(out, domain, pad_cells=pad_cells)

    out = base.clip_small_negatives(out, prov)
    out = base.complete_derived(out)
    out = base.order_dims(out)
    out = schema.finalize(out, product=prov.product,
                          references="Hersbach et al. (2020), doi:10.1002/qj.3803")
    return base.Fetched(out, prov)


def fetch(domain: Domain, start: str, end: str, variables: list[str] | None = None,
          cache_dir: str | Path = ".cache_era5", client=None,
          pressure_levels: list[int] | None = None) -> base.Fetched:
    """Download (or reuse the cache) and convert. The download box is snapped to the grid,
    so every cell touching the domain is kept (``pad_cells=0``)."""
    reqs = plan(domain, start, end, variables, cache_dir, pressure_levels)
    download(reqs, client=client)
    return from_files(reqs, domain=None, start=start, end=end)
