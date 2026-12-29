"""CR2MET v2.5 (Centro de Ciencia del Clima y la Resiliencia, CR2): daily precipitation and
temperature over continental Chile, 0.05 degree, as a **reference product** on its native grid.

Boisier, J. P. (2023), CR2MET v2.5, Zenodo, doi:10.5281/zenodo.7529682; Boisier et al. (2025),
HESS 29, doi:10.5194/hess-29-5185-2025. Server: https://ftp.cr2.cl/browse/cr2met/.

What was read on 29-dic-2026 (server listing, readme.pdf and three files) [C]:

- versions (readme): ``v2.5`` final, with a monthly adjustment of the anomalies against
  observations, not operational (the readme table says to 2021-01-01; the server has its
  files to December 2021); ``v2.5_R1`` the direct output of the regionalisation models,
  operational, ~3 months behind; ``v2.5_NRT`` as R1 with ERA5T, from 2023-01, ~9 days behind;
  ``v2.5_best`` **not a version**: for each month a copy of v2.5, else R1, else NRT;
- variables per version (server folders): v2.5 ``pr``, ``txn`` (tmin and tmax), ``tmean``,
  ``et0`` (files ``et0hsm``), ``sf`` (from 1979-01); R1 and NRT ``pr``, ``txn``, ``tmean``, ``et0``; best ``pr``, ``txn``,
  ``tmean``, ``et0``, ``spi``, ``spei`` (the indices are not read here);
- one NetCDF file per month and variable, the whole country (lat 800 x lon 220, centres from
  -56.975 to -17.025 and -76.975 to -66.025), ``int16`` with ``scale_factor``/``add_offset``
  and ``missing_value`` (decoded on reading), daily ``time`` labelled with the day itself
  ("days since" the last day of the previous month, values 1..n);
- a v2.5_best file names its source in the global attribute ``original_file`` (for example
  June 2022: ``.../v2.5_R1_day/CR2MET_pr_v2.5_R1_day_2022_06_005deg.nc``), so the version of
  each month is recorded;
- on the server, R1 and best start in 1959-02 and NRT in 2022-11 (the readme says 1960-01 and
  2023-01); in the El Yeso box ``tmax == tmin`` in 9-18 % of the cell-days of Dec 2021 and
  Jan 2022: a property of the product, kept as it is;
- **not stated** by the readme: the time window of a "day" (local or UTC, and its end hour)
  [T]. It is not stated in the Zenodo record or in the file attributes either (checked
  29-dic-2026). It is recorded as unknown, the daily labels are kept as dates, and no time
  shift is applied.

The product is kept as it is: daily, native units, native grid (regular lat-lon, WGS84),
nothing derived or filled, no correction between versions (the R1 -> v2.5 factor of the SPTC
proposal is not applied). It is written as a CF NetCDF with its provenance
(:func:`write`); it is not the hourly intermediate forcing format.
"""
from __future__ import annotations

import hashlib
import re
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos.domain import Domain
from forkairos.io import atomic_target
from forkairos.provenance import WRITE_ID_ATTR, Provenance, new_write_id

BASE = "https://ftp.cr2.cl"
DOWNLOAD = f"{BASE}/download/cr2met"
BROWSE = f"{BASE}/browse/cr2met"
VERSIONS = ("v2.5", "v2.5_R1", "v2.5_NRT", "v2.5_best")
# variable -> (server folder, tag in the file name)
FOLDERS = {"pr": ("pr", "pr"), "txn": ("txn", "tmin_tmax"), "tmean": ("tmean", "tmean"),
           "et0": ("et0", "et0hsm"), "sf": ("sf", "sf")}
AVAILABLE = {"v2.5": ("pr", "txn", "tmean", "et0", "sf"), "v2.5_R1": ("pr", "txn", "tmean", "et0"),
             "v2.5_NRT": ("pr", "txn", "tmean", "et0"), "v2.5_best": ("pr", "txn", "tmean", "et0")}
# first month on the server (listing of 29-dic-2026; the readme gives 1960-01 and 2023-01)
FIRST_MONTH = {"v2.5": "1960-01", "v2.5_R1": "1959-02", "v2.5_NRT": "2022-11", "v2.5_best": "1959-02"}
GRID_STEP = 0.05
GRID_OFFSET = 0.025                   # centres at x.x25 / x.x75 [C]
DOI = "10.5281/zenodo.7529682"
PRODUCT = "CR2MET v2.5 (CR2), daily, 0.05 deg, continental Chile"
DAY_CONVENTION = ("time window of the day not stated by the CR2MET readme, the Zenodo record or the file "
                  "attributes [T]; labels are the dates of the files, no time shift applied")


@dataclass
class Request:
    version: str
    variable: str
    month: pd.Timestamp
    url: str
    target: Path


def url(version: str, variable: str, month: pd.Timestamp) -> str:
    folder, tag = FOLDERS[variable]
    return (f"{DOWNLOAD}/{version}/{folder}/{version}_day/"
            f"CR2MET_{tag}_{version}_day_{month.year}_{month.month:02d}_005deg.nc")


def availability(version: str, variable: str, session=None, timeout: float = 60.0) -> list[str]:
    """Months (``YYYY-MM``) on the server for one version and variable, from its listing."""
    if version not in VERSIONS:
        raise ValueError(f"version must be one of {VERSIONS}")
    if variable not in AVAILABLE[version]:
        raise KeyError(f"{variable!r} is not in CR2MET {version}; it has {AVAILABLE[version]}")
    import requests
    session = session or requests.Session()
    folder, tag = FOLDERS[variable]
    r = session.get(f"{BROWSE}/{version}/{folder}/{version}_day/", timeout=timeout)
    r.raise_for_status()
    pat = re.compile(rf"CR2MET_{tag}_{re.escape(version)}_day_(\d{{4}})_(\d{{2}})_005deg\.nc")
    return sorted({f"{y}-{m}" for y, m in pat.findall(r.text)})


def plan(start: str, end: str, version: str = "v2.5", variables: list[str] | None = None,
         domain: Domain | None = None, cache_dir: str | Path = ".cache_cr2met") -> list[Request]:
    """One request per month and variable. The cache keeps the files cut to the domain box."""
    if version not in VERSIONS:
        raise ValueError(f"version must be one of {VERSIONS}")
    variables = list(dict.fromkeys(variables or ["pr", "txn"]))
    missing = [v for v in variables if v not in AVAILABLE[version]]
    if missing:
        raise KeyError(f"Not in CR2MET {version}: {missing}; it has {AVAILABLE[version]}")
    months = pd.date_range(pd.Timestamp(start).to_period("M").to_timestamp(), end, freq="MS")
    if months.empty or pd.Timestamp(start) > pd.Timestamp(end):
        raise ValueError(f"Empty period {start}..{end}")
    if months[0] < pd.Timestamp(FIRST_MONTH[version]):
        raise ValueError(f"CR2MET {version} starts in {FIRST_MONTH[version]}")
    box = _box(domain)
    btag = "chile" if box is None else "_".join(f"{v:+08.3f}" for v in box)
    cache = Path(cache_dir)
    return [Request(version, v, m, url(version, v, m),
                    cache / f"cr2met_{version}_{v}_{m:%Y_%m}_{btag}.nc") for v in variables for m in months]


def _box(domain: Domain | None):
    """[W, S, E, N] of the cells that overlap the domain, plus one cell around: the cell edges
    of CR2MET are the multiples of 0.05 degree (centres at x.x25 / x.x75)."""
    if domain is None:
        return None
    import math
    w, s, e, n = domain.bbox
    lo = lambda v: round((math.floor(round(v / GRID_STEP, 9)) - 1) * GRID_STEP, 6)   # noqa: E731
    hi = lambda v: round((math.ceil(round(v / GRID_STEP, 9)) + 1) * GRID_STEP, 6)    # noqa: E731
    return [lo(w), lo(s), hi(e), hi(n)]


def _version_of(attrs: dict, asked: str) -> str:
    """The version of a file: for v2.5_best, the one its ``original_file`` names."""
    if asked != "v2.5_best":
        return asked
    m = re.search(r"(v2\.5(?:_R1|_NRT)?)_day", str(attrs.get("original_file", "")))
    return m.group(1) if m else "unknown (no original_file attribute)"


def _check_grid(ds: xr.Dataset, where: str) -> None:
    for c in ("lat", "lon"):
        d = np.diff(ds[c].values)
        if ds.sizes[c] > 1 and (np.abs(d - GRID_STEP).max() > 1e-6):
            raise ValueError(f"{where}: {c} is not the regular 0.05 degree grid")
        r = np.round((ds[c].values - GRID_OFFSET) / GRID_STEP, 6)
        if np.abs(r - np.round(r)).max() > 1e-4:
            raise ValueError(f"{where}: {c} centres are not at x.x25 / x.x75")


def download(requests: list[Request], domain: Domain | None = None, session=None,
             timeout: float = 300.0, retries: int = 4) -> dict:
    """Download each month not cached yet (the whole national file, 7-22 MB), check it, cut it
    to the domain and keep the cut with the checksum and attributes of the original."""
    import requests as rq
    session = session or rq.Session()
    box = _box(domain)
    todo = [r for r in requests if not r.target.exists()]
    stats = {"files": len(todo), "MB": 0.0}
    for r in todo:
        err = None
        for attempt in range(retries):
            try:
                resp = session.get(r.url, timeout=timeout)
                if resp.status_code == 404:
                    raise FileNotFoundError(f"Not on the CR2 server: {r.url}")
                resp.raise_for_status()
                content = resp.content
                break
            except FileNotFoundError:
                raise
            except Exception as exc:
                err = exc
                time.sleep(min(60, 5 * 2 ** attempt))
        else:
            raise RuntimeError(f"CR2MET download of {r.url} failed: {err}")
        stats["MB"] += len(content) / 2**20
        r.target.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(suffix=".nc", dir=r.target.parent)
        import os
        os.close(fd)
        try:
            Path(tmp).write_bytes(content)
            with xr.open_dataset(tmp) as ds:
                _check_grid(ds, r.url)
                attrs = dict(ds.attrs)
                sub = ds.sortby("lat")
                if box is not None:
                    sub = sub.sel(lon=slice(box[0], box[2]), lat=slice(box[1], box[3]))
                    if sub.sizes["lat"] == 0 or sub.sizes["lon"] == 0:
                        raise ValueError(f"The domain {domain.bbox} is outside CR2MET")
                sub = sub.load()
                sub = sub.assign_coords(lat=np.round(sub.lat.values, 6), lon=np.round(sub.lon.values, 6))
            sub.attrs = {"cr2met_" + k: str(v) for k, v in attrs.items()
                         if k in ("original_file", "creation_date", "obs_file", "authors")}
            sub.attrs.update(source_url=r.url, source_md5=hashlib.md5(content).hexdigest(),
                             source_bytes=len(content), version_asked=r.version,
                             version_effective=_version_of(attrs, r.version))
            with atomic_target(r.target) as part:
                sub.to_netcdf(part)
        finally:
            Path(tmp).unlink(missing_ok=True)
    stats["MB"] = round(stats["MB"], 1)
    return stats


def from_files(requests: list[Request], start: str, end: str) -> tuple[xr.Dataset, Provenance]:
    """The daily dataset of the period (dates ``start``..``end``, all present) and its provenance."""
    prov = Provenance(product=PRODUCT)
    version = requests[0].version
    by_var: dict[str, list[xr.Dataset]] = {}
    composition = {}
    for r in requests:
        with xr.open_dataset(r.target) as ds:
            by_var.setdefault(r.variable, []).append(ds.load())
            composition.setdefault(f"{r.month:%Y-%m}", {})[r.variable] = ds.attrs.get("version_effective")
            prov.add_input(path=r.target)
            prov.inputs[-1].update(url=r.url, md5_original=ds.attrs.get("source_md5"),
                                   version_effective=ds.attrs.get("version_effective"),
                                   original_file=ds.attrs.get("cr2met_original_file", ""))
    parts = []
    for v, items in by_var.items():
        d = xr.concat(items, dim="time").sortby("time")
        parts.append(d.drop_vars([c for c in d.data_vars if c in ("cl_mask",)], errors="ignore"))
    out = xr.merge(parts, compat="override", combine_attrs="drop_conflicts")
    days = pd.date_range(start, end, freq="D")
    t = pd.DatetimeIndex(out.time.values).normalize()
    out = out.assign_coords(time=t).sel(time=slice(days[0], days[-1]))
    got = pd.DatetimeIndex(out.time.values)
    missing = days.difference(got)
    if len(missing) or got.has_duplicates:
        raise ValueError(f"CR2MET {version} {start}..{end}: {len(missing)} days missing "
                         f"(first {list(missing[:3].date)}), duplicates: {bool(got.has_duplicates)}")
    if "cl_mask" in parts[0]:
        out["cl_mask"] = parts[0]["cl_mask"]
    effective = sorted({x for m in composition.values() for x in m.values()})
    out.attrs = {"product": PRODUCT, "version_asked": version, "versions_effective": ",".join(effective),
                 "day_convention": DAY_CONVENTION, "doi": DOI, "source": BROWSE,
                 "grid": "regular lat-lon WGS84, 0.05 deg, centres at x.x25 / x.x75"}
    prov.config = {"adapter": "cr2met", "version_asked": version, "composition_by_month": composition,
                   "start": start, "end": end, "day_convention": DAY_CONVENTION, "doi": DOI}
    prov.notes += [f"Native CR2MET {version}: daily values, native units and grid; nothing derived, filled or corrected",
                   "No factor between versions applied (R1 and NRT are not adjusted to v2.5)"]
    if version == "v2.5_best":
        prov.notes.append("v2.5_best is a copy, month by month, of v2.5, else R1, else NRT: see "
                          "config.composition_by_month")
    return out, prov


def fetch(domain: Domain | None, start: str, end: str, version: str = "v2.5", variables: list[str] | None = None,
          cache_dir: str | Path = ".cache_cr2met", session=None) -> tuple[xr.Dataset, Provenance]:
    """Download (or reuse the cache) and assemble. ``domain=None`` keeps the whole country."""
    reqs = plan(start, end, version, variables, domain, cache_dir)
    stats = download(reqs, domain, session)
    ds, prov = from_files(reqs, start, end)
    prov.config["download"] = stats
    return ds, prov


def write(ds: xr.Dataset, path: str | Path, provenance: Provenance) -> Path:
    """Write the reference dataset as CF NetCDF (atomic) with its provenance record."""
    out = ds.copy()
    wid = new_write_id()
    out.attrs = {**out.attrs, "Conventions": "CF-1.7", WRITE_ID_ATTR: wid}
    out["lat"].attrs = {"standard_name": "latitude", "units": "degrees_north"}
    out["lon"].attrs = {"standard_name": "longitude", "units": "degrees_east"}
    # standard names that agree with the units CR2MET writes (pr mm/day, sf mm, temperatures in degC)
    std = {"pr": "lwe_precipitation_rate", "tmin": "air_temperature", "tmax": "air_temperature",
           "tmean": "air_temperature", "sf": "lwe_thickness_of_snowfall_amount"}
    cell = {"pr": "time: mean", "sf": "time: sum", "tmin": "time: minimum", "tmax": "time: maximum",
            "tmean": "time: mean"}
    for v in out.data_vars:
        if v in std:
            out[v].attrs.setdefault("standard_name", std[v])
            out[v].attrs.setdefault("cell_methods", cell[v])
    enc = {v: {"zlib": True, "complevel": 4} for v in out.data_vars}
    path = Path(path)
    with atomic_target(path) as tmp:
        out.to_netcdf(tmp, encoding=enc)
    provenance.config = {**provenance.config, "writer": {"format": "cr2met-native-cf"}}
    provenance.write(path, write_id=wid)
    return path
