"""ECMWF IFS HRES forecasts from ECMWF Open Data, into the intermediate format.

ECMWF publishes the high-resolution IFS forecast (HRES, stream ``oper``) as open data,
CC BY 4.0, without account: https://www.ecmwf.int/en/forecasts/datasets/open-data.
The archive is mirrored on Google Cloud (``gs://ecmwf-open-data``, the default here,
fast) and on AWS (``s3://ecmwf-forecasts``, which answers "SlowDown" to bursts).
Checked on 27-dic-2026 by reading the ``.index`` files of the archive:

- one GRIB2 file per run and step, global, with a JSON-lines ``.index`` giving the byte
  range of every field, so only the fields needed are downloaded (HTTP Range); each field
  is still the whole globe (~0.3 MB at 0.25 degree, ~1.5 MB at 0.1 degree);
- three layouts: ``{date}/{HH}z/0p25/oper/...-fc.grib2`` (early 2024),
  ``{date}/{HH}z/ifs/0p25/oper/...-fc.grib2`` and, at 0.1 degree since the 12 UTC run of
  20-oct-2026, ``{date}/{HH}z/ifs/0p1/oper/...-fc-sfc.grib2`` and ``-fc-pl.grib2``;
- regular lat-lon grid from 90 to -90 and from -180 eastwards; packing CCSDS (ecCodes);
- the fields a snow model needs are not there from the start: dewpoint and downward
  radiation (``2d``, ``ssrd``, ``strd``) from 6-mar-2024, the model altitude (``z`` at step
  0) from 3-dic-2024, snowfall and cloud cover (``sf``, ``tcc``) from 21-nov-2025;
- pressure levels 1000-50 hPa (13; 10 hPa added at 0.1 degree): ``t``, ``r``, ``gh``.

**This is a forecast, not a reanalysis.** A continuous series is stitched from the 00 and
12 UTC runs with lead times 3 to 12 h: day D holds the eight 3-hour intervals of D
(valid times D 03:00 ... D+1 00:00), from the runs of D 00 UTC and D 12 UTC. Accumulated
fields (since the start of the run) are differenced within each run, so each 3-hour
total belongs to one run and never mixes two. The time step is **3 h**: the MuSA writer
then needs ``dt = 10800`` in the MuSA configuration.

Units are checked against the GRIB ``units`` key of every field before converting.
"""
from __future__ import annotations

import hashlib
import json
import logging
import math
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import schema
from forkairos.adapters import base
from forkairos.domain import Domain
from forkairos.provenance import Provenance
from forkairos.units import relative_humidity_mixed_to_water, to_canonical

log = logging.getLogger(__name__)

MIRRORS = ("https://storage.googleapis.com/ecmwf-open-data",
           "https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com")
RESOLUTIONS = {"0p25": 0.25, "0p1": 0.1}
# First day with complete files (00 and 12 UTC) at each resolution.
FIRST_DAY = {"0p25": "2024-03-06", "0p1": "2026-10-21"}
# canonical -> (GRIB shortName, expected GRIB units, accumulated since the run start)
VARIABLES = {
    "tas":  ("2t", "K", False),
    "tdps": ("2d", "K", False),
    "pr":   ("tp", "m", True),
    "prsn": ("sf", "m of water equivalent", True),
    "rsds": ("ssrd", "J m-2", True),
    "rlds": ("strd", "J m-2", True),
    "uas":  ("10u", "m s-1", False),
    "vas":  ("10v", "m s-1", False),
    "ps":   ("sp", "Pa", False),
    "clt":  ("tcc", "(0 - 1)", False),
}
# First day each field is in the 0.25 degree archive (checked 27-dic-2026).
FIELD_FROM = {"tdps": "2024-03-06", "rsds": "2024-03-06", "rlds": "2024-03-06",
              "prsn": "2025-11-21", "clt": "2025-11-21"}
OROG_FROM = {"0p25": "2024-12-03", "0p1": "2026-10-21"}
DEFAULT = ["tas", "tdps", "pr", "rsds", "rlds", "uas", "vas", "ps"]
# pressure levels: canonical -> (shortName, units)
PLEV_VARIABLES = {"ta": ("t", "K"), "hur": ("r", "%"), "zg": ("gh", "gpm")}
LEVELS = (1000, 925, 850, 700, 600, 500, 400, 300, 250, 200, 150, 100, 50)
RUNS = (0, 12)
STEPS = (3, 6, 9, 12)
STEP_S = 3 * 3600.0
G0 = 9.80665
# Approximate size of one global field (MB), for estimates (measured 27-dic-2026).
MB_FIELD = {"0p25": {"sfc": 0.3, "pl": 0.9}, "0p1": {"sfc": 1.5, "pl": 5.0}}
PRODUCT = "ECMWF IFS HRES forecast (ECMWF Open Data, CC BY 4.0)"

# ecCodes is not safe to call from several threads (its definitions load on first use):
# decoding goes one message at a time; the downloads stay parallel.
_ECCODES = threading.Lock()

Getter = Callable[[str, "tuple[int, int] | None"], bytes]   # path, (start, end incl.) -> bytes


@dataclass
class Request:
    variables: list[str]   # canonical names in the file, or ["orog"]
    body: dict
    target: Path
    dataset: str = "ecmwf-open"


# --------------------------------------------------------------------------- grid

def snapped_area(domain: Domain, step: float) -> list[float]:
    """[N, W, S, E] snapped outwards to the grid of spacing ``step``."""
    w, s, e, n = domain.bbox
    q = lambda v, f: round(f(round(v / step, 6)) * step, 6)   # noqa: E731
    return [q(n, math.ceil), q(w, math.floor), q(s, math.floor), q(e, math.ceil)]


def box_index(area: list[float], step: float):
    """Rows and columns of the global grid (90..-90, -180 eastwards) inside ``area``."""
    n, w, s, e = area
    ni = round(360 / step)
    rows = np.arange(round((90 - n) / step), round((90 - s) / step) + 1)
    cols = (round((w + 180) / step) + np.arange(round((e - w) / step) + 1)) % ni
    lat = np.round(90 - rows * step, 6)
    lon = np.round(((cols * step) % 360) - 180, 6)
    return rows, cols, lat, lon


def run_stem(run: pd.Timestamp) -> str:
    return run.strftime("%Y%m%d%H0000")


def candidates(run: pd.Timestamp, step: int, res: str, kind: str) -> list[str]:
    """Paths (without extension) where the file of a run, step and kind ("sfc" or "pl")
    may be, in the layouts used over time."""
    d, hh, stem = run.strftime("%Y%m%d"), f"{run.hour:02d}z", run_stem(run)
    if res == "0p1":
        return [f"{d}/{hh}/ifs/0p1/oper/{stem}-{step}h-oper-fc-{kind}"]
    return [f"{d}/{hh}/ifs/0p25/oper/{stem}-{step}h-oper-fc", f"{d}/{hh}/0p25/oper/{stem}-{step}h-oper-fc"]


# --------------------------------------------------------------------------- plan

def _tag(items) -> str:
    return hashlib.sha1(",".join(map(str, items)).encode()).hexdigest()[:8]


def plan(domain: Domain, start: str, end: str, variables: list[str] | None = None,
         cache_dir: str | Path = ".cache_ecmwf_open", pressure_levels: list[int] | None = None,
         resolution: str = "0p25") -> list[Request]:
    """One file per day (eight 3-hour steps, see the module notes) and one with the altitude."""
    if resolution not in RESOLUTIONS:
        raise ValueError(f"resolution must be one of {list(RESOLUTIONS)}")
    variables = list(dict.fromkeys(variables or DEFAULT))
    unknown = [v for v in variables if v not in VARIABLES]
    if unknown:
        raise KeyError(f"Not available from ECMWF Open Data here: {unknown}. Available: {sorted(VARIABLES)}")
    days = pd.date_range(start, end, freq="D")
    if days.empty:
        raise ValueError(f"Empty period {start}..{end}")
    first = pd.Timestamp(FIRST_DAY[resolution])
    if days[0] < first:
        raise ValueError(f"ECMWF Open Data at {resolution} starts on {first.date()} "
                         f"(asked from {days[0].date()})")
    late = {v: FIELD_FROM[v] for v in variables if v in FIELD_FROM and days[0] < pd.Timestamp(FIELD_FROM[v])}
    if late:
        raise ValueError(f"Not in ECMWF Open Data before these dates: {late}")
    levels = sorted({int(x) for x in pressure_levels}, reverse=True) if pressure_levels else []
    bad = [x for x in levels if x not in LEVELS]
    if bad:
        raise ValueError(f"Pressure levels not in ECMWF Open Data: {bad}. Available: {LEVELS}")
    step = RESOLUTIONS[resolution]
    area = snapped_area(domain, step)
    atag = "_".join(f"{v:+08.2f}" for v in area)
    vtag = _tag(sorted(variables) + [f"p{x}" for x in levels])
    cache = Path(cache_dir)
    reqs = [Request(variables + (list(PLEV_VARIABLES) if levels else []),
                    {"day": d.strftime("%Y-%m-%d"), "area": area, "resolution": resolution, "levels": levels},
                    cache / f"eod_{resolution}_{d:%Y-%m-%d}_{atag}_{vtag}.nc") for d in days]
    orog_day = max(days[0], pd.Timestamp(OROG_FROM[resolution]))
    reqs.append(Request(["orog"], {"day": orog_day.strftime("%Y-%m-%d"), "area": area, "resolution": resolution},
                        cache / f"eod_{resolution}_orog_{orog_day:%Y-%m-%d}_{atag}.nc", "ecmwf-open-orog"))
    return reqs


def traffic_gb(requests: list[Request]) -> float:
    """Approximate download volume of the requests not cached yet (GB)."""
    mb = 0.0
    for r in requests:
        if r.target.exists():
            continue
        size = MB_FIELD[r.body["resolution"]]
        if r.dataset == "ecmwf-open-orog":
            mb += size["sfc"]
            continue
        nsfc = len([v for v in r.variables if v in VARIABLES])
        mb += len(RUNS) * len(STEPS) * (nsfc * size["sfc"] + 3 * len(r.body["levels"]) * size["pl"])
    return mb / 1024


# --------------------------------------------------------------------------- download

def http_getter(mirrors: tuple[str, ...] = MIRRORS, timeout: float = 120.0, retries: int = 6,
                pool: int = 16) -> Getter:
    """GET a path (or a byte range of it) from the first mirror that has it, with retries."""
    import requests

    session = requests.Session()
    session.mount("https://", requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=pool))

    def get(path: str, byte_range: tuple[int, int] | None = None) -> bytes:
        headers = {"Range": f"bytes={byte_range[0]}-{byte_range[1]}"} if byte_range else {}
        err: Exception | None = None
        for mirror in mirrors:
            for attempt in range(retries):
                try:
                    r = session.get(f"{mirror}/{path}", headers=headers, timeout=timeout)
                    if r.status_code in (200, 206):
                        return r.content
                    if r.status_code in (403, 404):
                        err = FileNotFoundError(f"{path} not found ({r.status_code})")
                        break                      # not on this mirror: try the next one
                    err = RuntimeError(f"HTTP {r.status_code} for {path}")
                except Exception as exc:           # connection problems: retry
                    err = exc
                time.sleep(min(60, 2 ** attempt))
        if isinstance(err, FileNotFoundError):
            raise err
        raise RuntimeError(f"ECMWF Open Data download of {path} failed: {err}")
    return get


def read_index(getter: Getter, run: pd.Timestamp, step: int, res: str, kind: str) -> tuple[str, list[dict]]:
    """The GRIB path and its index entries, from the first layout that exists."""
    for stem in candidates(run, step, res, kind):
        try:
            raw = getter(stem + ".index", None)
        except FileNotFoundError:
            continue
        return stem + ".grib2", [json.loads(line) for line in raw.decode().splitlines() if line.strip()]
    raise FileNotFoundError(f"No ECMWF Open Data file for run {run} step {step} h at {res} ({kind})")


def _ranges(entries: list[dict]) -> list[list[dict]]:
    """Group index entries whose bytes are contiguous, to fetch each group at once."""
    groups: list[list[dict]] = []
    for e in sorted(entries, key=lambda x: x["_offset"]):
        if groups and groups[-1][-1]["_offset"] + groups[-1][-1]["_length"] == e["_offset"]:
            groups[-1].append(e)
        else:
            groups.append([e])
    return groups


def decode(raw: bytes, rows, cols) -> tuple[dict, np.ndarray]:
    """Keys and the values in the box of one GRIB message."""
    import eccodes  # optional dependency: pip install "forkairos[hres]"

    with _ECCODES:
        h = eccodes.codes_new_from_message(raw)
        try:
            keys = {k: eccodes.codes_get(h, k) for k in ("shortName", "units", "Ni", "Nj",
                                                           "latitudeOfFirstGridPointInDegrees",
                                                           "longitudeOfFirstGridPointInDegrees",
                                                           "jScansPositively")}
            values = eccodes.codes_get_values(h)
        finally:
            eccodes.codes_release(h)
    if keys["jScansPositively"] or abs(keys["latitudeOfFirstGridPointInDegrees"] - 90) > 1e-6 \
            or abs(keys["longitudeOfFirstGridPointInDegrees"] % 360 - 180) > 1e-6:
        raise ValueError(f"Unexpected grid in ECMWF Open Data: {keys}")
    grid = values.reshape(keys["Nj"], keys["Ni"])
    return keys, grid[np.ix_(rows, cols)].astype("float64")


def _units(u: str) -> str:
    return u.replace("**", "")


def fetch_fields(getter: Getter, run: pd.Timestamp, step: int, res: str, kind: str,
                 wanted: dict[tuple[str, str], str], rows, cols) -> dict[tuple[str, str], np.ndarray]:
    """Fields of one file: ``wanted`` maps (shortName, level or "") to the expected units."""
    path, index = read_index(getter, run, step, res, kind)
    # a surface field has no level ("sfc"); a pressure-level field has levtype "pl"
    entries = [e for e in index if (e["param"], e.get("levelist", "")) in wanted
               and e.get("levtype") == ("pl" if e.get("levelist") else "sfc")]
    found = {(e["param"], e.get("levelist", "")) for e in entries}
    missing = sorted(set(wanted) - found)
    if missing:
        raise KeyError(f"{path} lacks {missing}")
    out = {}
    for group in _ranges(entries):
        a = group[0]["_offset"]
        raw = getter(path, (a, group[-1]["_offset"] + group[-1]["_length"] - 1))
        for e in group:
            keys, field = decode(raw[e["_offset"] - a:e["_offset"] - a + e["_length"]], rows, cols)
            key = (e["param"], e.get("levelist", ""))
            if _units(keys["units"]) != wanted[key]:
                raise ValueError(f"{key} in {path} has units {keys['units']!r}, expected {wanted[key]!r}")
            out[key] = field
    return out


def _write_day(r: Request, getter: Getter, pool: ThreadPoolExecutor, attrs: dict) -> None:
    res, levels, day = r.body["resolution"], r.body["levels"], pd.Timestamp(r.body["day"])
    rows, cols, lat, lon = box_index(r.body["area"], RESOLUTIONS[res])
    sfc_vars = [v for v in r.variables if v in VARIABLES]
    sfc_want = {(VARIABLES[v][0], ""): VARIABLES[v][1] for v in sfc_vars}
    pl_want = {(s, str(lv)): u for s, u in PLEV_VARIABLES.values() for lv in levels}
    if res == "0p1":     # surface and pressure levels in two files
        jobs = [("sfc", sfc_want)] + ([("pl", pl_want)] if pl_want else [])
    else:                # 0.25 degree: one file with both
        jobs = [("sfc", {**sfc_want, **pl_want})]
    tasks = [(day + pd.Timedelta(hours=hh), st, kind, want)
             for hh in RUNS for st in STEPS for kind, want in jobs]

    def one(t):
        run, st, kind, want = t
        return (run, st), fetch_fields(getter, run, st, res, kind, want, rows, cols)

    results: dict = {}
    for key, fields in pool.map(one, tasks):
        results.setdefault(key, {}).update(fields)
    times, data = [], {v: [] for v in r.variables}
    for hh in RUNS:
        run = day + pd.Timedelta(hours=hh)
        prev = {v: 0.0 for v in sfc_vars}
        for st in STEPS:
            times.append(run + pd.Timedelta(hours=st))
            f = results[(run, st)]
            for v in sfc_vars:
                short, units, acc = VARIABLES[v]
                x = f[(short, "")]
                if acc:
                    x, prev[v] = x - prev[v], x
                data[v].append(x)
            if pl_want:
                for v, (short, _) in PLEV_VARIABLES.items():
                    data[v].append(np.stack([f[(short, str(lv))] for lv in levels]))
    out = xr.Dataset(coords={"time": pd.DatetimeIndex(times), "lat": lat, "lon": lon})
    for v in sfc_vars:
        short, units, acc = VARIABLES[v]
        da = xr.DataArray(np.stack(data[v]), dims=("time", "lat", "lon"))
        u = "1" if units == "(0 - 1)" else units
        out[v] = to_canonical(da, u, interval_s=STEP_S if acc else None)
    if pl_want:
        out = out.assign_coords(plev=np.asarray(levels, dtype="float64") * 100.0)
        for v in PLEV_VARIABLES:
            out[v] = (("time", "plev", "lat", "lon"), np.stack(data[v]))
    out.attrs = attrs
    _save(out, r.target)


def _write_orog(r: Request, getter: Getter, attrs: dict) -> None:
    res = r.body["resolution"]
    rows, cols, lat, lon = box_index(r.body["area"], RESOLUTIONS[res])
    run = pd.Timestamp(r.body["day"])
    f = fetch_fields(getter, run, 0, res, "sfc", {("z", ""): "m2 s-2"}, rows, cols)
    out = xr.Dataset({"orog": (("lat", "lon"), f[("z", "")] / G0)}, coords={"lat": lat, "lon": lon})
    out.attrs = {**attrs, "orog_run": str(run)}
    _save(out, r.target)


def _save(ds: xr.Dataset, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(target.name + ".part")
    ds.to_netcdf(tmp)
    tmp.replace(target)


def download(requests: list[Request], getter: Getter | None = None, workers: int = 8) -> list[Path]:
    """Download the files not cached yet, a day at a time (a failure keeps the days
    already written; running again downloads only what is missing)."""
    todo = [r for r in requests if not r.target.exists()]
    if not todo:
        return [r.target for r in requests]
    getter = getter or http_getter()
    attrs = {"source": MIRRORS[0], "license": "CC BY 4.0 (ECMWF Open Data)",
             "runs": ",".join(f"{h:02d}" for h in RUNS), "steps_h": ",".join(map(str, STEPS))}
    t0, n = time.time(), len(todo)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, r in enumerate(todo, 1):
            if r.dataset == "ecmwf-open-orog":
                _write_orog(r, getter, attrs)
            else:
                _write_day(r, getter, pool, attrs)
            log.info("ECMWF %d/%d %s (%.0f s)", i, n, r.target.name, time.time() - t0)
    return [r.target for r in requests]


# --------------------------------------------------------------------------- convert

def from_files(requests: list[Request], start: str | None = None, end: str | None = None) -> base.Fetched:
    """Build the intermediate dataset from the daily files (see :func:`plan`)."""
    prov = Provenance(product=PRODUCT)
    res = requests[0].body["resolution"]
    prov.config = {"adapter": "ecmwf_open", "conventions": base.CONVENTIONS["ecmwf_open"], "resolution": res, "start": start, "end": end,
                   "runs_utc": list(RUNS), "steps_h": list(STEPS), "mirror": MIRRORS[0]}
    days, orog = [], None
    for r in requests:
        prov.add_input(path=r.target)
        with xr.open_dataset(r.target) as ds:
            if r.dataset == "ecmwf-open-orog":
                orog, orog_run = ds["orog"].load(), ds.attrs.get("orog_run", r.body["day"])
            else:
                days.append(ds.load())
    if orog is None:
        raise ValueError("The altitude file (orog) is missing from the requests")
    out = xr.concat(days, dim="time").sortby("time")
    out["orog"] = orog
    if "plev" in out.coords:
        out = out.sortby("plev", ascending=False)
        out["plev"].attrs = {"standard_name": "air_pressure", "units": "Pa"}
    out = base.normalise_lon(out)
    if start or end:
        out = base.select_period(out, start, end)
    out = base.require_period(out, start, end, "3h", what=PRODUCT)
    for v in out.data_vars:
        out[v].attrs = {}
    first = pd.Timestamp(days[0]["time"].values[0]) if days else None
    prov.notes += [
        "HRES forecast, not a reanalysis: runs of 00 and 12 UTC, lead times 3-12 h, stitched",
        "Time step 3 h: fluxes are means over the 3 hours ending at the time stamp "
        "(accumulations differenced within each run)",
        f"Day D covers D 03:00 to D+1 00:00 UTC (first time {first})",
        f"Model altitude (orog) from the run of {orog_run} (geopotential at step 0 / g0)",
    ]
    if requests[0].body.get("levels"):
        prov.notes.append("Pressure levels from ECMWF Open Data (ta, hur from r, zg from gh in gpm)")
        if "hur" in out and "ta" in out:
            out["hur"] = relative_humidity_mixed_to_water(out["hur"], out["ta"])
            out.attrs["forkairos_hur_basis"] = ("liquid water (converted from the IFS mixed phase: over water above 0 C, over ice below -23 C, quadratic in between); assumed for Open Data r: same IFS paramId 157 as "
                                                "ERA5 [H]")
            prov.notes.append("hur converted from ECMWF's mixed-phase relative humidity to relative humidity "
                              "over liquid water (same vapour pressure), the convention of hurs")
    out = base.clip_small_negatives(out, prov)
    out = base.complete_derived(out)
    out = base.order_dims(out)
    out = schema.finalize(out, product=PRODUCT, **{schema.HEIGHTS_ATTR: "2 10"}, source="ECMWF Open Data (data.ecmwf.int), CC BY 4.0")
    return base.Fetched(out, prov)


def fetch(domain: Domain, start: str, end: str, variables: list[str] | None = None,
          cache_dir: str | Path = ".cache_ecmwf_open", pressure_levels: list[int] | None = None,
          resolution: str = "0p25", getter: Getter | None = None, workers: int = 8) -> base.Fetched:
    """Download (or reuse the cache) and convert. The box is snapped outwards to the grid,
    so every cell touching the domain is kept."""
    reqs = plan(domain, start, end, variables, cache_dir, pressure_levels, resolution)
    download(reqs, getter=getter, workers=workers)
    return from_files(reqs, start=start, end=end)
