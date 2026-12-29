"""ERA5 hourly single levels (Copernicus CDS), into the intermediate format.

Two halves, so the conversion can be tested without network:

- :func:`plan` and :func:`download` build and run the CDS requests: **one per month
  and dataset, with all the variables together**, for **exactly** the requested
  days (v0.1 asked for the cartesian product of years x months x days), with a
  cache name that includes the area and the variables (v0.1 reused another
  basin's file). The area is snapped outwards to the 0.25 degree grid. The cell
  altitude comes from the invariant geopotential.
- :func:`from_files` converts downloaded NetCDF files.

Why one request per month and dataset (checked on the CDS, 22-dic-2026): since
the "Data Stores Service protection measures" the CDS rejects a request when the
user already has too many queued for the same dataset ("Maximum number queued
requests for this dataset has been reached. Please configure your scripts to
request data sequentially"), and a request then waited about 5.5 h in the queue
before running for one minute. One request per variable (11 a month) was
therefore days per month; bundling makes the queue wait once per month.

Assumptions (CDS documentation for ERA5 hourly single levels; to keep checked):
accumulated variables (``tp``, ``sf``, ``ssrd``, ``strd``) are sums over the
hour ending at ``valid_time``. ERA5-Land is different (accumulated since
00 UTC) and is **not** handled here.
"""
from __future__ import annotations

import hashlib
import logging
import math
import tempfile
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import xarray as xr

from forkairos import schema
from forkairos.adapters import base
from forkairos.domain import Domain
from forkairos.provenance import Provenance
from forkairos.units import relative_humidity_mixed_to_water, to_canonical

log = logging.getLogger(__name__)

DATASET = "reanalysis-era5-single-levels"
DATASET_PLEV = "reanalysis-era5-pressure-levels"
# pressure-level canonical -> (CDS request name, short name in the NetCDF)
PLEV_VARIABLES = {"ta": ("temperature", "t"), "hur": ("relative_humidity", "r"), "zg": ("geopotential", "z")}
GRID = 0.25
G0 = 9.80665  # m s-2, to turn geopotential into altitude
# Text of the CDS answer when the per-dataset queue is full: worth waiting and retrying.
QUEUE_FULL = "maximum number queued"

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
    variables: list[str]   # canonical names in the file, or ["orog"] for the invariant
    body: dict
    target: Path
    dataset: str = DATASET

    @property
    def variable(self) -> str:
        """The single variable of a one-variable request (kept for older callers)."""
        return self.variables[0] if len(self.variables) == 1 else ",".join(self.variables)


def snapped_area(domain: Domain) -> list[float]:
    """CDS area [N, W, S, E], snapped outwards to the 0.25 degree grid."""
    w, s, e, n = domain.bbox
    return [math.ceil(n / GRID) * GRID, math.floor(w / GRID) * GRID,
            math.floor(s / GRID) * GRID, math.ceil(e / GRID) * GRID]


def _area_tag(area: list[float]) -> str:
    return "_".join(f"{v:+08.2f}" for v in area)


def _vars_tag(variables: list[str]) -> str:
    """Short, order-independent tag of a variable set, for the cache name."""
    return hashlib.sha1(",".join(sorted(variables)).encode()).hexdigest()[:8]


def plan(domain: Domain, start: str, end: str, variables: list[str] | None = None,
         cache_dir: str | Path = ".cache_era5", pressure_levels: list[int] | None = None) -> list[Request]:
    """CDS requests: one per month with all ``variables``, one per month with the
    pressure levels if ``pressure_levels`` (hPa) is given (temperature, relative
    humidity and geopotential, dataset ``reanalysis-era5-pressure-levels``), and one
    for the invariant altitude.
    """
    variables = list(dict.fromkeys(variables or DEFAULT))
    unknown = [v for v in variables if v not in VARIABLES]
    if unknown:
        raise KeyError(f"Not available from ERA5 here: {unknown}. Available: {sorted(VARIABLES)}")
    cache = Path(cache_dir)
    area = snapped_area(domain)
    tag = _area_tag(area)
    vtag = _vars_tag(variables)
    days = pd.date_range(start, end, freq="D")
    if days.empty:
        raise ValueError(f"Empty period {start}..{end}")
    levels = sorted({int(x) for x in pressure_levels}, reverse=True) if pressure_levels else []

    # The last interval of the period ends at end+1 00:00 (fluxes are stamped at the end
    # of their interval): that stamp is added to the last month's request, or, when the
    # period ends on a month's last day, asked for alone (one small extra request).
    after = days[-1] + pd.Timedelta(days=1)
    groups = [(y, m, list(g), list(range(24))) for (y, m), g in
              days.to_series().groupby([days.year, days.month])]
    y, m, g, hours = groups[-1]
    if (after.year, after.month) == (y, m):
        groups[-1] = (y, m, g + [after], hours)
    else:
        groups.append((after.year, after.month, [after], [0]))

    reqs = []
    for year, month, group, hours in groups:
        when = {"year": [f"{year}"], "month": [f"{month:02d}"],
                "day": [f"{d.day:02d}" for d in group],
                "time": [f"{h:02d}:00" for h in hours]}
        common = {"area": area, "data_format": "netcdf", "download_format": "unarchived"}
        span = f"{year}-{month:02d}-{group[0].day:02d}-{group[-1].day:02d}" + ("" if len(hours) == 24 else "_00h")
        reqs.append(Request(variables, {
            "product_type": ["reanalysis"],
            "variable": [VARIABLES[v][0] for v in variables], **when, **common,
        }, cache / f"era5_{span}_{tag}_{vtag}.nc"))
        if levels:
            lvtag = "-".join(str(x) for x in levels)
            reqs.append(Request(list(PLEV_VARIABLES), {
                "product_type": ["reanalysis"],
                "variable": [c for c, _ in PLEV_VARIABLES.values()],
                "pressure_level": [str(x) for x in levels], **when, **common,
            }, cache / f"era5plev_{lvtag}_{span}_{tag}.nc", DATASET_PLEV))
    reqs.append(Request(["orog"], {
        "product_type": ["reanalysis"], "variable": ["geopotential"],
        "year": ["2000"], "month": ["01"], "day": ["01"], "time": ["00:00"],
        "area": area, "data_format": "netcdf", "download_format": "unarchived",
    }, cache / f"era5_orog_{tag}.nc"))
    return reqs


def _unpack(tmp: Path, target: Path) -> None:
    """Move the CDS answer to ``target``. Mixing instantaneous and accumulated
    variables, the CDS answers with a zip of several NetCDF (one per step type):
    they are merged into one file."""
    if not zipfile.is_zipfile(tmp):
        tmp.replace(target)
        return
    with tempfile.TemporaryDirectory() as d, zipfile.ZipFile(tmp) as z:
        members = [n for n in z.namelist() if n.endswith(".nc")]
        if not members:
            raise ValueError(f"The CDS answer {tmp.name} has no NetCDF inside")
        parts = []
        for n in members:
            path = Path(z.extract(n, d))
            with xr.open_dataset(path) as ds:
                parts.append(ds.load())
        part = target.with_name(target.name + ".part")     # atomic: a cancelled job leaves no half file
        xr.merge(parts, compat="override", join="outer").to_netcdf(part)
        part.replace(target)
    tmp.unlink()


def download(requests: list[Request], client=None, retry_wait: float = 120.0,
             max_wait: float = 24 * 3600.0, parallel_datasets: bool = True) -> list[Path]:
    """Run the requests that are not cached yet. Needs ``cdsapi`` and a ``~/.cdsapirc``.

    The CDS rejects a request when the user already has too many queued for the same
    dataset, so the requests of each dataset are sent **one after another**; the two
    datasets (single and pressure levels) go in parallel if ``parallel_datasets``.
    A rejection for a full queue is retried every ``retry_wait`` seconds, up to
    ``max_wait`` in all. Other errors are collected: the files already downloaded stay
    cached, so running again asks only for what is missing.
    """
    todo = [r for r in requests if not r.target.exists()]
    if not todo:
        return [r.target for r in requests]
    if client is None:
        import cdsapi  # optional dependency: pip install "forkairos[era5]"

        def make_client():
            return cdsapi.Client()
    else:
        def make_client():
            return client

    def run(r: Request, cds) -> None:
        r.target.parent.mkdir(parents=True, exist_ok=True)
        tmp = r.target.with_suffix(".part")
        waited = 0.0
        while True:
            try:
                cds.retrieve(r.dataset, r.body, str(tmp))
                break
            except Exception as exc:
                if QUEUE_FULL not in str(exc).lower() or waited >= max_wait:
                    raise
                time.sleep(retry_wait)
                waited += retry_wait
        _unpack(tmp, r.target)

    t0, n, done, lock = time.time(), len(todo), [0], threading.Lock()

    def run_queue(queue: list[Request]) -> list[str]:
        cds, errors = make_client(), []
        for r in queue:
            try:
                run(r, cds)
            except Exception as exc:  # keep going; report all at the end
                errors.append(f"{r.target.name}: {exc}")
            with lock:                # progress line, read by the app
                done[0] += 1
                log.info("CDS %d/%d %s (%.0f s)", done[0], n, r.target.name, time.time() - t0)
        return errors

    queues: dict[str, list[Request]] = {}
    for r in todo:
        queues.setdefault(r.dataset, []).append(r)
    if parallel_datasets and len(queues) > 1:
        with ThreadPoolExecutor(max_workers=len(queues)) as pool:
            errors = [e for errs in pool.map(run_queue, queues.values()) for e in errs]
    else:
        errors = [e for q in queues.values() for e in run_queue(q)]
    if errors:
        raise RuntimeError(f"{len(errors)} of {len(todo)} CDS requests failed (the rest are cached):\n"
                           + "\n".join(errors))
    return [r.target for r in requests]


def _open(path: Path) -> xr.Dataset:
    ds = xr.open_dataset(path)
    ren = {k: v for k, v in {"valid_time": "time", "latitude": "lat", "longitude": "lon",
                             "pressure_level": "plev"}.items() if k in ds.variables}
    ds = ds.rename(ren)
    return ds.drop_vars([c for c in ("number", "expver") if c in ds.variables])


PRODUCT = "ERA5 hourly single levels (Copernicus CDS)"
PLEV_NOTE = "Pressure levels from reanalysis-era5-pressure-levels (ta, hur, zg)"


def from_files(requests: list[Request], domain: Domain | None = None,
               start: str | None = None, end: str | None = None, pad_cells: int = 0,
               product: str = PRODUCT, adapter: str = "era5", dataset: str = DATASET,
               plev_note: str = PLEV_NOTE) -> base.Fetched:
    """Build the intermediate dataset from downloaded files (see :func:`plan`).

    ``product``, ``adapter``, ``dataset`` and ``plev_note`` only change the provenance:
    other sources of the same ERA5 fields (:mod:`forkairos.adapters.era5_arco`) write
    files with this layout and reuse the conversion."""
    prov = Provenance(product=product)
    prov.config = {"adapter": adapter, "conventions": base.CONVENTIONS[adapter], "dataset": dataset,
                   "start": start, "end": end,
                   "domain": repr(domain) if domain else None}
    prov.notes.append("Accumulations assumed to cover the hour ending at the time stamp")

    by_var: dict[str, list[xr.Dataset]] = {}
    orog = None
    for r in requests:
        prov.add_input(path=r.target)
        ds = _open(r.target)
        if r.variables == ["orog"]:
            z = ds["z"].squeeze(drop=True)
            orog = (z / G0).drop_vars([c for c in z.coords if c not in ("lat", "lon")])
        else:
            for v in r.variables:
                by_var.setdefault(v, []).append(ds)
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
        prov.notes.append(plev_note)
    if "hur" in out and "ta" in out:
        out["hur"] = relative_humidity_mixed_to_water(out["hur"], out["ta"])
        out.attrs["forkairos_hur_basis"] = ("liquid water (converted from the IFS mixed phase: over water above 0 C, over ice below -23 C, quadratic in between); ERA5 documents the mixed phase [C]")
        prov.notes.append("hur converted from ECMWF's mixed-phase relative humidity to relative humidity "
                          "over liquid water (same vapour pressure), the convention of hurs")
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
        out = base.select_period(out, start, end)
    out = base.require_period(out, start, end, "1h", what=prov.product)
    if domain is not None:
        out = base.select_domain(out, domain, pad_cells=pad_cells)

    out = base.clip_small_negatives(out, prov)
    out = base.complete_derived(out)
    out = base.order_dims(out)
    out = schema.finalize(out, product=prov.product, **{schema.HEIGHTS_ATTR: "2 10"}, 
                          references="Hersbach et al. (2020), doi:10.1002/qj.3803")
    return base.Fetched(out, prov)


def fetch(domain: Domain, start: str, end: str, variables: list[str] | None = None,
          cache_dir: str | Path = ".cache_era5", client=None,
          pressure_levels: list[int] | None = None, retry_wait: float = 120.0) -> base.Fetched:
    """Download (or reuse the cache) and convert. The download box is snapped to the grid,
    so every cell touching the domain is kept (``pad_cells=0``)."""
    reqs = plan(domain, start, end, variables, cache_dir, pressure_levels)
    download(reqs, client=client, retry_wait=retry_wait)
    return from_files(reqs, domain=None, start=start, end=end)
