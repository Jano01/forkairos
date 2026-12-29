"""ERA5 hourly from Google's public ARCO copy, into the intermediate format.

Same fields as :mod:`forkairos.adapters.era5` (Copernicus CDS), without account,
queue or cost limit: ``gs://gcp-public-data-arco-era5``, read over plain HTTPS
(Carver et al., ARCO-ERA5, https://github.com/google-research/arco-era5). Checked on
23-dic-2026 by reading the store metadata:

- store ``ar/full_37-1h-0p25deg-chunk-1.zarr-v3`` (Zarr v2 layout), hourly, 0.25 degree,
  1940-01-01 to ``valid_time_stop`` (final ERA5, ~3 months behind) and
  ``valid_time_stop_era5t`` (preliminary ERA5T, ~1 week behind);
- the variable names are the CDS request names (``2m_temperature``...), units as the CDS;
  time is "hours since 1900-01-01", so the chunk of an hour is its index;
- **each chunk is one hour of the whole globe** (721 x 1440, blosc-lz4, ~2.5 MB a single
  level field; ~85 MB a pressure-level field, with its 37 levels). A small basin still
  downloads the whole globe and cuts it on the fly. Measured on 23-dic-2026: one day of
  8 surface variables, 0.47 GB in ~20 s (a month ~15 GB, ~10 min); one day of the
  pressure levels (t, z, q), 6 GB in ~140 s (a month ~185 GB, ~1 h 15 min).
- no relative humidity on pressure levels: it is derived from the specific humidity with
  the IFS saturation over water, ice or mixed phase (as the CDS ``relative_humidity``).
  It does **not** reproduce the CDS ``relative_humidity`` exactly (El Yeso, 1-jul-2020):
  above ground, median difference 0.6-3 points and 99th percentile 10-14 points (600 and
  500 hPa). [H] the CDS interpolates relative humidity itself, here it comes from the
  interpolated specific humidity. Below the model surface the ECMWF convention is
  applied instead (:func:`underground_humidity`). Temperature and geopotential are identical.

The downloaded box is written as one NetCDF per day with the layout of the CDS files
(``valid_time``, ``latitude``, ``longitude``, CDS short names), so the conversion is the
one of :func:`forkairos.adapters.era5.from_files` and both sources can be compared field
by field: the surface fields and the altitude equal the CDS download to the CDS packing
precision (relative difference <= 5e-4, El Yeso, 1-2 jul 2020), including the timing of
the accumulations (``tp``, ``sf``, ``ssrd``, ``strd``: the hour ending at the stamp).
"""
from __future__ import annotations

import json
import logging
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
import xarray as xr

from forkairos.adapters import base, era5
from forkairos.adapters.era5 import DEFAULT, GRID, Request, snapped_area
from forkairos.domain import Domain

log = logging.getLogger(__name__)

STORE = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
EPOCH = pd.Timestamp("1900-01-01")
NLAT, NLON = 721, 1440                # 90 .. -90, 0 .. 359.75
LEVELS = (1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 125, 150, 175, 200, 225, 250, 300, 350, 400,
          450, 500, 550, 600, 650, 700, 750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000)
# canonical -> (ARCO name, CDS short name written to the file); the rest as era5.VARIABLES
VARIABLES = {k: (v[0], v[1]) for k, v in era5.VARIABLES.items()}
# pressure-level ARCO arrays downloaded; hur is derived from hus
PLEV_ARRAYS = {"t": "temperature", "z": "geopotential", "q": "specific_humidity"}
OROG_ARRAY = "geopotential_at_surface"
OROG_TIME = pd.Timestamp("2000-01-01")     # invariant field: any hour
# Approximate compressed size of one chunk, for estimates (measured 23-dic-2026).
MB_SINGLE, MB_PLEV = 2.5, 85.0
PRODUCT = "ERA5 hourly (Google ARCO-ERA5 copy of the Copernicus reanalysis)"

Getter = Callable[[str], bytes]   # relative path in the store -> raw bytes


# --------------------------------------------------------------------------- grid

def hour_index(t: pd.Timestamp) -> int:
    return int((pd.Timestamp(t) - EPOCH) / pd.Timedelta(hours=1))


def box_index(area: list[float]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Rows and columns of the global grid inside ``area`` [N, W, S, E] (snapped),
    and their latitudes and longitudes (in -180..180). Handles a box across 0 deg."""
    n, w, s, e = area
    rows = np.arange(round((90 - n) / GRID), round((90 - s) / GRID) + 1)
    ncol = round((e - w) / GRID) + 1
    cols = (round((w % 360) / GRID) + np.arange(ncol)) % NLON
    lat = 90 - rows * GRID
    lon = ((cols * GRID + 180) % 360) - 180
    return rows, cols, lat, lon


# --------------------------------------------------------------------------- plan

def _days(start: str, end: str) -> pd.DatetimeIndex:
    days = pd.date_range(start, end, freq="D")
    if days.empty:
        raise ValueError(f"Empty period {start}..{end}")
    return days


def plan(domain: Domain, start: str, end: str, variables: list[str] | None = None,
         cache_dir: str | Path = ".cache_era5_arco",
         pressure_levels: list[int] | None = None) -> list[Request]:
    """One file per day with all ``variables``, one per day with the pressure levels
    (``ta``, ``hur``, ``zg``) if ``pressure_levels`` (hPa) is given, and the altitude.

    With pressure levels, ``tas`` and ``tdps`` are always downloaded: they give the
    relative humidity of the levels below the model surface (see :func:`underground_humidity`)."""
    variables = list(dict.fromkeys(variables or DEFAULT))
    if pressure_levels:
        variables += [v for v in ("tas", "tdps") if v not in variables]
    unknown = [v for v in variables if v not in VARIABLES]
    if unknown:
        raise KeyError(f"Not available from ERA5 here: {unknown}. Available: {sorted(VARIABLES)}")
    levels = sorted({int(x) for x in pressure_levels}, reverse=True) if pressure_levels else []
    bad = [x for x in levels if x not in LEVELS]
    if bad:
        raise ValueError(f"Pressure levels not in ARCO-ERA5: {bad}. Available: {LEVELS}")
    cache = Path(cache_dir)
    area = snapped_area(domain)
    tag = era5._area_tag(area)
    vtag = era5._vars_tag(variables)
    reqs = []
    days = _days(start, end)
    # whole days, plus the stamp end+1 00:00 that closes the last interval of the period
    spans = [(day, 24) for day in days] + [(days[-1] + pd.Timedelta(days=1), 1)]
    for day, n in spans:
        d = day.strftime("%Y-%m-%d")
        sfx = "" if n == 24 else "_00h"
        reqs.append(Request(variables, {"day": d, "hours": n, "area": area,
                                        "arrays": [VARIABLES[v][0] for v in variables]},
                            cache / f"arco_{d}{sfx}_{tag}_{vtag}.nc", "arco-single"))
        if levels:
            lvtag = "-".join(str(x) for x in levels)
            reqs.append(Request(list(era5.PLEV_VARIABLES), {"day": d, "hours": n, "area": area, "levels": levels,
                                                            "arrays": list(PLEV_ARRAYS.values())},
                                cache / f"arcoplev_{lvtag}_{d}{sfx}_{tag}.nc", "arco-plev"))
    reqs.append(Request(["orog"], {"area": area, "arrays": [OROG_ARRAY]},
                        cache / f"arco_orog_{tag}.nc", "arco-orog"))
    return reqs


def traffic_gb(requests: list[Request]) -> float:
    """Approximate download volume of the requests not cached yet (GB)."""
    mb = 0.0
    for r in requests:
        if r.target.exists():
            continue
        if r.dataset == "arco-single":
            mb += r.body.get("hours", 24) * len(r.body["arrays"]) * MB_SINGLE
        elif r.dataset == "arco-plev":
            mb += r.body.get("hours", 24) * len(r.body["arrays"]) * MB_PLEV
        else:
            mb += MB_SINGLE
    return mb / 1024


# --------------------------------------------------------------------------- download

def http_getter(store: str = STORE, timeout: float = 120.0, retries: int = 5, pool: int = 32) -> Getter:
    """GET ``store/path`` with retries (anonymous: the bucket is public)."""
    import requests

    session = requests.Session()
    session.mount("https://", requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=pool))

    def get(path: str) -> bytes:
        for attempt in range(retries):
            try:
                r = session.get(f"{store}/{path}", timeout=timeout)
                if r.status_code == 200:
                    return r.content
                if r.status_code == 404:
                    raise FileNotFoundError(f"{path} is not in ARCO-ERA5 (404)")
                err = RuntimeError(f"HTTP {r.status_code} for {path}")
            except FileNotFoundError:
                raise
            except Exception as exc:        # connection problems: retry
                err = exc
            time.sleep(min(60, 2 ** attempt))
        raise RuntimeError(f"ARCO-ERA5 download of {path} failed after {retries} attempts: {err}")
    return get


def metadata(getter: Getter) -> dict:
    """The consolidated metadata of the store (``.zmetadata``)."""
    return json.loads(getter(".zmetadata"))["metadata"]


def _decode(raw: bytes, shape: tuple[int, ...]) -> np.ndarray:
    import numcodecs  # optional dependency: pip install "forkairos[arco]"

    return np.frombuffer(numcodecs.Blosc().decode(raw), dtype="<f4").reshape(shape)


def _field(getter: Getter, array: str, hour: int, rows, cols, levels_idx=None) -> np.ndarray:
    """One hour of one array, cut to the box (and to ``levels_idx`` if pressure levels)."""
    if levels_idx is None:
        g = _decode(getter(f"{array}/{hour}.0.0"), (NLAT, NLON))
        return g[np.ix_(rows, cols)].copy()
    g = _decode(getter(f"{array}/{hour}.0.0.0"), (len(LEVELS), NLAT, NLON))
    return g[np.ix_(levels_idx, rows, cols)].copy()


def relative_humidity_ifs(t: np.ndarray, q: np.ndarray, p_pa: np.ndarray) -> np.ndarray:
    """Relative humidity (%) from temperature (K), specific humidity and pressure (Pa),
    with the IFS saturation: over water above 0 C, over ice below -23 C, a quadratic
    blend in between (IFS Cy41r2 documentation, Part IV, sect. 7.2.1; as the CDS
    ``relative_humidity`` of ERA5)."""
    t0, ti = 273.16, 250.16
    esw = 611.21 * np.exp(17.502 * (t - t0) / (t - 32.19))
    esi = 611.21 * np.exp(22.587 * (t - t0) / (t + 0.7))
    alpha = np.clip((t - ti) / (t0 - ti), 0.0, 1.0) ** 2
    es = alpha * esw + (1 - alpha) * esi
    eps = 0.621981                                   # Rd / Rv
    e = q * p_pa / (eps + (1 - eps) * q)
    return 100.0 * e / es


def _es_water(t):
    return 611.21 * np.exp(17.502 * (t - 273.16) / (t - 32.19))


def relative_humidity_ifs_dewpoint(t, td):
    """Relative humidity (%) from 2 m temperature and dewpoint (K): vapour pressure from the
    dewpoint over water (as ECMWF defines ``2d``), saturation with the IFS mixed phase."""
    t0, ti = 273.16, 250.16
    esi = 611.21 * np.exp(22.587 * (t - t0) / (t + 0.7))
    alpha = np.clip((t - ti) / (t0 - ti), 0.0, 1.0) ** 2
    return 100.0 * _es_water(td) / (alpha * _es_water(t) + (1 - alpha) * esi)


def underground_humidity(ds: xr.Dataset) -> tuple[xr.Dataset, float]:
    """Relative humidity on the levels below the model surface, by the ECMWF convention.

    Below the model orography ECMWF keeps the relative humidity (and the wind) constant,
    equal to the lowest model level, and extrapolates the temperature from the surface
    (ECMWF 2011, as cited by Fiddes and Gruber 2014, sect. 2.2, doi:10.5194/gmd-7-387-2014).
    Deriving it from the specific humidity there, with the extrapolated (warmer)
    temperature, gives air that is far too dry (58 against 89 % at 700 hPa in El Yeso,
    1-7 jul 2020). ARCO has no lowest model level, so the 2 m humidity of the cell
    (``tas``, ``tdps``; relative to liquid water, the convention of ``hur``) stands for it.
    Returns the dataset and the
    fraction of level values replaced."""
    if not {"hur", "zg", "orog", "tas", "tdps"} <= set(ds.variables):
        return ds, 0.0
    below = ds["zg"] < ds["orog"]
    near = 100.0 * _es_water(ds["tdps"]) / _es_water(ds["tas"])   # over water, as hur after from_files
    hur = ds["hur"].where(~below, near).transpose(*ds["hur"].dims)
    hur.attrs = ds["hur"].attrs
    ds = ds.assign(hur=hur)
    return ds, float(below.mean())


def _write_day(r: Request, getter: Getter, pool: ThreadPoolExecutor, attrs: dict) -> None:
    rows, cols, lat, lon = box_index(r.body["area"])
    day = pd.Timestamp(r.body["day"])
    n = int(r.body.get("hours", 24))
    hours = [hour_index(day) + h for h in range(n)]
    times = pd.date_range(day, periods=n, freq="h")
    coords = {"valid_time": times, "latitude": lat, "longitude": lon}
    if r.dataset == "arco-single":
        tasks = [(a, h) for a in r.body["arrays"] for h in hours]
        fields = list(pool.map(lambda ah: _field(getter, ah[0], ah[1], rows, cols), tasks))
        out = xr.Dataset(coords=coords)
        for i, (v, a) in enumerate(zip(r.variables, r.body["arrays"])):
            out[VARIABLES[v][1]] = (("valid_time", "latitude", "longitude"),
                                    np.stack(fields[n * i:n * (i + 1)]))
    else:  # pressure levels
        levels = r.body["levels"]
        li = np.array([LEVELS.index(x) for x in levels])
        tasks = [(a, h) for a in r.body["arrays"] for h in hours]
        fields = list(pool.map(lambda ah: _field(getter, ah[0], ah[1], rows, cols, li), tasks))
        arr = {short: np.stack(fields[n * i:n * (i + 1)]) for i, short in enumerate(PLEV_ARRAYS)}
        p = np.asarray(levels, dtype="f8")[None, :, None, None] * 100.0
        dims = ("valid_time", "pressure_level", "latitude", "longitude")
        out = xr.Dataset({"t": (dims, arr["t"]), "z": (dims, arr["z"]),
                          "r": (dims, relative_humidity_ifs(arr["t"].astype("f8"), arr["q"].astype("f8"), p))},
                         coords={**coords, "pressure_level": np.asarray(levels, dtype="f8")})
    out.attrs = attrs
    _save(out, r.target)


def _write_orog(r: Request, getter: Getter, attrs: dict) -> None:
    rows, cols, lat, lon = box_index(r.body["area"])
    z = _field(getter, OROG_ARRAY, hour_index(OROG_TIME), rows, cols)
    out = xr.Dataset({"z": (("latitude", "longitude"), z)}, coords={"latitude": lat, "longitude": lon})
    out.attrs = attrs
    _save(out, r.target)


def _save(ds: xr.Dataset, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_suffix(".part")
    ds.to_netcdf(tmp)
    tmp.replace(target)


def download(requests: list[Request], getter: Getter | None = None, workers: int = 16,
             plev_workers: int = 3) -> list[Path]:
    """Download the files not cached yet, a day at a time (a failure keeps the days
    already written; running again downloads only what is missing).

    ``workers`` chunks are fetched at once for single levels; pressure-level chunks
    are ~150 MB decoded each, so they go ``plev_workers`` at a time.
    """
    todo = [r for r in requests if not r.target.exists()]
    if not todo:
        return [r.target for r in requests]
    getter = getter or http_getter()
    meta = metadata(getter)
    attrs = meta.get(".zattrs", {})
    stop, stop_t = attrs.get("valid_time_stop"), attrs.get("valid_time_stop_era5t")
    missing = {a for r in todo for a in r.body["arrays"]} - {k.split("/")[0] for k in meta if "/" in k}
    if missing:
        raise KeyError(f"Not in the ARCO-ERA5 store: {sorted(missing)}")
    last = max((pd.Timestamp(r.body["day"]) + pd.Timedelta(hours=int(r.body.get("hours", 24)) - 1)
                for r in todo if "day" in r.body), default=None)
    if last is not None and stop_t and last > pd.Timestamp(stop_t):
        raise ValueError(f"ARCO-ERA5 reaches {stop_t} (ERA5T); the period needs stamps up to {last} "
                         "(a day's last interval ends at 00:00 of the next day)")
    file_attrs = {"source": STORE, "arco_last_updated": str(attrs.get("last_updated", "")),
                  "arco_valid_time_stop": str(stop or ""), "arco_valid_time_stop_era5t": str(stop_t or "")}
    t0, n = time.time(), len(todo)
    with ThreadPoolExecutor(max_workers=workers) as single, ThreadPoolExecutor(max_workers=plev_workers) as plev:
        for i, r in enumerate(todo, 1):
            if r.dataset == "arco-orog":
                _write_orog(r, getter, file_attrs)
            else:
                prelim = stop and pd.Timestamp(r.body["day"]) > pd.Timestamp(stop)
                _write_day(r, getter, single if r.dataset == "arco-single" else plev,
                           {**file_attrs, "era5t": "yes" if prelim else "no"})
            log.info("ARCO-ERA5 %d/%d %s (%.0f s)", i, n, r.target.name, time.time() - t0)
    return [r.target for r in requests]


# --------------------------------------------------------------------------- convert

def from_files(requests: list[Request], domain: Domain | None = None,
               start: str | None = None, end: str | None = None, pad_cells: int = 0) -> base.Fetched:
    """Build the intermediate dataset from the daily files (see :func:`plan`)."""
    f = era5.from_files(requests, domain, start, end, pad_cells, product=PRODUCT, adapter="era5_arco",
                        dataset=STORE, plev_note="Pressure levels from ARCO-ERA5 (ta, zg; hur derived from "
                                                 "specific humidity with the IFS saturation: not "
                                                 "identical to the CDS relative_humidity)")
    f.ds, frac = underground_humidity(f.ds)
    if frac:
        f.provenance.notes.append(
            f"hur below the model surface ({100 * frac:.1f} % of the level values) set to the 2 m relative "
            "humidity of the cell (ECMWF keeps relative humidity constant below the surface)")
    prelim = []
    for r in requests:
        if r.dataset != "arco-orog":
            with xr.open_dataset(r.target) as ds:
                if ds.attrs.get("era5t") == "yes":
                    prelim.append(r.body["day"])
    if prelim:
        f.provenance.notes.append(f"Preliminary ERA5T data (may still change) for {len(prelim)} day(s): "
                                  f"{min(prelim)}..{max(prelim)}")
    return f


def fetch(domain: Domain, start: str, end: str, variables: list[str] | None = None,
          cache_dir: str | Path = ".cache_era5_arco", pressure_levels: list[int] | None = None,
          getter: Getter | None = None, workers: int = 16) -> base.Fetched:
    """Download (or reuse the cache) and convert; cells as :func:`forkairos.adapters.era5.fetch`."""
    reqs = plan(domain, start, end, variables, cache_dir, pressure_levels)
    download(reqs, getter=getter, workers=workers)
    return from_files(reqs, domain=None, start=start, end=end)
