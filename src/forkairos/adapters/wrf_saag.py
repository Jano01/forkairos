"""WRF-SAAG (NCAR): 4 km convection-permitting WRF over South America, current climate, into
the intermediate format on its **native Lambert grid**.

Product: Rasmussen, Liu, Ikeda and Dominguez (2022), "Multi-decadal convection-permitting
simulation of current climate over South America using WRF", NCAR GDEX d616000,
doi:10.5065/6XQW-ZB02 (CC BY 4.0). This adapter supports **this product**, not any WRF run:
the file layout, the variable names, the projection and the accumulation settings below were
read from its files on 29-dic-2026 [C], and a generic WRF reader would need each checked again.

What was read from the files (``INVARIANT/wrfconstants_SAAG.nc`` and
``hist2D/200101/wrf2d_d01_2001-01-01_000000.nc``), 29-dic-2026 [C]:

- WRF V4.1.5; Lambert conformal (``MAP_PROJ=1``), ``TRUELAT1=-5``, ``TRUELAT2=-40``,
  ``STAND_LON=-58``, centre ``CEN_LAT=-22.000015``, ``CEN_LON=-58``; mass grid 1471 x 2027
  (west_east x south_north), ``DX=DY=4000`` m; lat -57.6..15.4, lon -98.5..-17.5;
- one NetCDF4 file per hour, ``hist2D/YYYYMM/wrf2d_d01_YYYY-MM-DD_HHMMSS.nc`` (~0.8 GB, 217
  variables, each 2D field in 4 chunks of 1014 x 736, shuffle + gzip); first file
  1999-12-31 00:00, last 2022-01-01 00:00;
- ``CU_PHYSICS=0`` (no cumulus scheme): ``PREC_ACC_NC`` is the total precipitation;
  ``PREC_ACC_DT=60`` (minutes), ``BUCKET_MM=100``, ``BUCKET_J=1e9``; ``RADT=5`` minutes;
- static fields in the constants file: ``HGT`` (terrain height, m), ``XLAT``/``XLONG``,
  ``COSALPHA``/``SINALPHA`` (rotation of the grid), ``LANDMASK``.

Variables (WRF -> forkairos):

- ``T2`` (K) -> ``tas``; ``PSFC`` (Pa) -> ``ps``; instantaneous at the stamp;
- ``Q2`` ("QV at 2 M", water vapour **mixing ratio**, kg kg-1) -> ``huss = Q2 / (1 + Q2)``;
  ``hurs`` over liquid water from ``huss``, ``ps`` and ``tas`` (Magnus over water, the basis
  of ``hurs`` in forkairos);
- ``U10``/``V10`` are **grid-relative**; rotated to east/north with the WRF formula
  ``u_e = U cos(a) - V sin(a)``, ``v_n = V cos(a) + U sin(a)`` (``COSALPHA``, ``SINALPHA``);
- ``PREC_ACC_NC``/``SNOW_ACC_NC`` (mm over ``PREC_ACC_DT``) -> ``pr``/``prsn``, the hour ending
  at the stamp (see :data:`CONVENTIONS` for what is checked);
- ``ACSWDNB``/``ACLWDNB`` (J m-2 accumulated since the start of the simulation, with the
  bucket counters ``I_ACSWDNB``/``I_ACLWDNB``: total = AC + I x ``BUCKET_J``), differenced
  between consecutive hours -> ``rsds``/``rlds``, means over the hour ending at the stamp.
  The first hour of a period therefore needs the file of the hour before it.

Access (29-dic-2026): the HTTPS server of NCAR GDEX (``data.gdex.ucar.edu``) answers byte
ranges [C], so only the HDF5 chunks that hold the domain are downloaded: about 1.4-2.5 MB per
variable and hour, whatever the size of the domain (a chunk is 1014 x 736 cells). The THREDDS
server (OPeNDAP, NetCDF Subset Service) lists the files but answered 503 for data that day; the
AWS bucket named in the AWS registry (``saag-wrf``) does not exist. Files already downloaded
(for example a copy on a cluster) are read with ``root=`` (same layout below the root).

Scaling, regridding and the model writers need a regular lat-lon source grid: a WRF-SAAG
intermediate file stays on its native grid (see ``docs/desarrollo/FUENTES_v03.md``).
"""
from __future__ import annotations

import hashlib
import json
import logging
import threading
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import schema
from forkairos.adapters import base
from forkairos.domain import Domain
from forkairos.provenance import Provenance
from forkairos.units import saturation_vapour_pressure

log = logging.getLogger(__name__)

BASE_URL = "https://data.gdex.ucar.edu/d616000"
THREDDS = "https://tds.gdex.ucar.edu/thredds"
CONSTANTS = "INVARIANT/wrfconstants_SAAG.nc"
FIRST_STAMP = pd.Timestamp("1999-12-31 00:00")
LAST_STAMP = pd.Timestamp("2022-01-01 00:00")
PRODUCT = ("WRF-SAAG current climate (NCAR GDEX d616000, 4 km convection-permitting WRF over South "
           "America; doi:10.5065/6XQW-ZB02)")
DOI = "10.5065/6XQW-ZB02"
LICENSE = "CC BY 4.0 (NCAR GDEX d616000)"
# Projection of the mass grid, from the global attributes [C]; WRF uses a sphere of 6370 km.
GRID = {"truelat1": -5.0, "truelat2": -40.0, "stand_lon": -58.0, "cen_lat": -22.000015258789062,
        "cen_lon": -58.0, "dx": 4000.0, "dy": 4000.0, "nx": 1471, "ny": 2027}
EARTH_RADIUS = 6370000.0
CHUNK = (1014, 736)                        # rows, columns of a stored chunk [C]
STEP = pd.Timedelta("1h")
# canonical -> raw WRF fields needed
RAW = {"tas": ("T2",), "huss": ("Q2",), "hurs": ("Q2", "PSFC", "T2"), "ps": ("PSFC",),
       "uas": ("U10", "V10"), "vas": ("U10", "V10"), "pr": ("PREC_ACC_NC",), "prsn": ("SNOW_ACC_NC",),
       "rsds": ("ACSWDNB", "I_ACSWDNB"), "rlds": ("ACLWDNB", "I_ACLWDNB")}
DEFAULT = ["tas", "hurs", "huss", "ps", "uas", "vas", "pr", "prsn", "rsds", "rlds"]
STATIC = ("XLAT", "XLONG", "HGT", "COSALPHA", "SINALPHA", "LANDMASK")
ACCUMULATED_J = {"rsds": ("ACSWDNB", "I_ACSWDNB"), "rlds": ("ACLWDNB", "I_ACLWDNB")}
# compressed size of one chunk (MB), measured 29-dic-2026, for estimates
MB_CHUNK = {"T2": 1.43, "PREC_ACC_NC": 1.18, "I_ACSWDNB": 0.05, "I_ACLWDNB": 0.05, "ACSWDNB": 2.13}
MB_CHUNK_DEFAULT = 2.5

_H5 = threading.Lock()     # h5py is not thread-safe: metadata reads go one at a time


def crs_proj4() -> str:
    g = GRID
    return (f"+proj=lcc +lat_1={g['truelat1']} +lat_2={g['truelat2']} +lat_0={g['cen_lat']} "
            f"+lon_0={g['stand_lon']} +x_0=0 +y_0=0 +a={EARTH_RADIUS} +b={EARTH_RADIUS} +units=m +no_defs")


def grid_xy(j: np.ndarray, i: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Lambert coordinates (m) of mass-grid rows ``j`` and columns ``i``: the domain is centred
    on (CEN_LAT, CEN_LON), the WRF definition. Checked against XLAT/XLONG by the verification."""
    g = GRID
    from pyproj import Transformer
    tr = Transformer.from_crs("EPSG:4326", crs_proj4(), always_xy=True)
    x0, y0 = tr.transform(g["cen_lon"], g["cen_lat"])
    x = x0 + (np.asarray(i, dtype="f8") - (g["nx"] - 1) / 2) * g["dx"]
    y = y0 + (np.asarray(j, dtype="f8") - (g["ny"] - 1) / 2) * g["dy"]
    return y, x


def hourly_path(t: pd.Timestamp) -> str:
    return f"hist2D/{t:%Y%m}/wrf2d_d01_{t:%Y-%m-%d_%H%M%S}.nc"


# --------------------------------------------------------------------------- sources

class Source:
    """Where the files are read from. ``read(path, names, window)`` -> ({name: 2D array},
    global attributes of the file)."""
    kind = "abstract"

    def read(self, path: str, names: list[str], window: tuple[int, int, int, int]) -> tuple[dict, dict]:
        raise NotImplementedError

    def describe(self) -> str:
        return self.kind


def _window_of(d, window):
    j0, j1, i0, i1 = window
    return (0, slice(j0, j1), slice(i0, i1)) if d.ndim == 3 else (slice(j0, j1), slice(i0, i1))


def _plain_attrs(h) -> dict:
    out = {}
    for k, v in h.attrs.items():
        if isinstance(v, bytes):
            v = v.decode()
        elif hasattr(v, "tolist"):
            v = v.tolist()
            v = v[0] if isinstance(v, list) and len(v) == 1 else v
        out[k] = v
    return out


class LocalSource(Source):
    """Files already on disk, in the GDEX layout below ``root`` (``INVARIANT/...``,
    ``hist2D/YYYYMM/...``), whole or cut, as long as the names and the WRF grid are kept."""
    kind = "local"

    def __init__(self, root: str | Path):
        self.root = Path(root)

    def _file(self, path):
        f = self.root / path
        if not f.exists():
            raise FileNotFoundError(f"WRF-SAAG file not found: {f}")
        return f

    def read(self, path, names, window):
        import h5py
        with _H5, h5py.File(self._file(path), "r") as h:
            missing = [n for n in names if n not in h]
            if missing:
                raise KeyError(f"{path} lacks {missing}")
            return {n: np.asarray(h[n][_window_of(h[n], window)]) for n in names}, _plain_attrs(h)

    def describe(self):
        return f"local files below {self.root}"


class HttpSource(Source):
    """NCAR GDEX over HTTPS with byte ranges: the HDF5 metadata is read with h5py through
    fsspec, then the chunks that hold the window are fetched in parallel and decoded here
    (shuffle + zlib, the filters of every WRF-SAAG field, checked per field)."""
    kind = "https"

    def __init__(self, base_url: str = BASE_URL, workers: int = 12, timeout: float = 180.0, retries: int = 5):
        import requests
        self.base, self.workers, self.timeout, self.retries = base_url.rstrip("/"), workers, timeout, retries
        self.session = requests.Session()
        self.session.mount("https://", requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=workers))
        self.bytes = 0
        self._lock = threading.Lock()

    def url(self, path):
        return f"{self.base}/{path}"

    def _range(self, url, start, size) -> bytes:
        err = None
        for attempt in range(self.retries):
            try:
                r = self.session.get(url, headers={"Range": f"bytes={start}-{start + size - 1}"}, timeout=self.timeout)
                if r.status_code == 404:
                    raise FileNotFoundError(f"WRF-SAAG file not on the server: {url}")
                if r.status_code == 206 and len(r.content) == size:
                    with self._lock:
                        self.bytes += size
                    return r.content
                err = RuntimeError(f"HTTP {r.status_code}, {len(r.content)} of {size} bytes for {url}")
            except FileNotFoundError:
                raise
            except Exception as exc:              # connection problems: retry
                err = exc
            time.sleep(min(60, 2 ** attempt))
        raise RuntimeError(f"WRF-SAAG download failed: {err}")

    def _layout(self, path, names, window):
        """Per field: dtype, chunk shape, and the (offset, size, row, col) of the chunks needed."""
        import fsspec
        import h5py
        j0, j1, i0, i1 = window
        fs = fsspec.filesystem("http")
        out = {}
        with _H5, fs.open(self.url(path), "rb", block_size=256 * 1024, cache_type="bytes") as f:
            h = h5py.File(f, "r")
            attrs = _plain_attrs(h)
            missing = [n for n in names if n not in h]
            if missing:
                raise KeyError(f"{path} lacks {missing}")
            for n in names:
                d = h[n]
                if d.compression != "gzip" or d.fletcher32 or d.scaleoffset is not None or d.chunks is None:
                    raise ValueError(f"{n} in {path}: unexpected storage {d.compression}, chunks {d.chunks}")
                cr, cc = d.chunks[-2:]
                parts = []
                for r0 in range(j0 // cr * cr, j1, cr):
                    for c0 in range(i0 // cc * cc, i1, cc):
                        info = d.id.get_chunk_info_by_coord((0, r0, c0) if d.ndim == 3 else (r0, c0))
                        if info.filter_mask:
                            raise ValueError(f"{n} in {path}: a filter was skipped for chunk {(r0, c0)}")
                        parts.append((info.byte_offset, info.size, r0, c0))
                out[n] = (d.dtype, (cr, cc), d.shuffle, parts)
        return out, attrs

    @staticmethod
    def decode(raw: bytes, dtype, shape, shuffle: bool) -> np.ndarray:
        b = zlib.decompress(raw)
        n, isz = int(np.prod(shape)), np.dtype(dtype).itemsize
        if shuffle:
            b = np.frombuffer(b, np.uint8).reshape(isz, n).T.tobytes()
        return np.frombuffer(b, dtype=dtype).reshape(shape)

    def read(self, path, names, window):
        j0, j1, i0, i1 = window
        layout, attrs = self._layout(path, names, window)
        url = self.url(path)
        jobs = [(n, p) for n, (_, _, _, parts) in layout.items() for p in parts]
        with ThreadPoolExecutor(self.workers) as pool:
            raws = list(pool.map(lambda job: self._range(url, job[1][0], job[1][1]), jobs))
        out = {n: np.empty((j1 - j0, i1 - i0), dtype=layout[n][0]) for n in names}
        for (n, (_, _, r0, c0)), raw in zip(jobs, raws):
            dtype, shape, shuffle, _ = layout[n]
            a = self.decode(raw, dtype, shape, shuffle)
            rs, re_ = max(j0, r0), min(j1, r0 + shape[0])
            cs, ce = max(i0, c0), min(i1, c0 + shape[1])
            out[n][rs - j0:re_ - j0, cs - i0:ce - i0] = a[rs - r0:re_ - r0, cs - c0:ce - c0]
        return out, attrs

    def describe(self):
        return f"HTTPS byte ranges from {self.base}"


def access_status(timeout: float = 30.0) -> dict:
    """Which access mechanisms answer now (HEAD or a tiny GET; no data downloaded)."""
    import requests
    out = {}
    probes = {"https_gdex": f"{BASE_URL}/{CONSTANTS}",
              "thredds_catalog": f"{THREDDS}/catalog/files/d616000/hist2D/catalog.html",
              "thredds_opendap": f"{THREDDS}/dodsC/files/d616000/{CONSTANTS}.dds",
              "aws_registry_bucket": "https://saag-wrf.s3.us-west-2.amazonaws.com/?list-type=2&max-keys=1"}
    for k, u in probes.items():
        try:
            r = requests.head(u, timeout=timeout, allow_redirects=True) if k == "https_gdex" else \
                requests.get(u, timeout=timeout, stream=True)
            out[k] = {"url": u, "status": r.status_code,
                      "byte_ranges": r.headers.get("Accept-Ranges") == "bytes" if k == "https_gdex" else None}
            r.close()
        except Exception as exc:
            out[k] = {"url": u, "status": None, "error": type(exc).__name__}
    out["globus"] = {"note": "Globus endpoint of GDEX d616000 (needs a Globus account; not probed)"}
    out["local"] = {"note": "files already downloaded, read with root=..."}
    return out


def availability() -> dict:
    """The temporal and spatial availability of the product (checked 29-dic-2026)."""
    from pyproj import Transformer
    tr = Transformer.from_crs(crs_proj4(), "EPSG:4326", always_xy=True)
    y, x = grid_xy(np.array([0, GRID["ny"] - 1]), np.array([0, GRID["nx"] - 1]))
    corners = [tuple(round(v, 2) for v in tr.transform(xx, yy)) for yy in y for xx in x]
    return {"first_stamp": str(FIRST_STAMP), "last_stamp": str(LAST_STAMP), "step": "PT1H",
            "complete_days": [str((FIRST_STAMP + pd.Timedelta("1D")).date()),
                              str((LAST_STAMP - pd.Timedelta("1D")).date())],
            "grid": {**GRID, "crs": crs_proj4()}, "corners_lon_lat": corners,
            "variables": sorted(RAW), "doi": DOI, "license": LICENSE}


# --------------------------------------------------------------------------- plan

@dataclass
class Request:
    kind: str                           # "static" or "hour"
    path: str                           # path on the server or below the root
    names: list[str]
    window: tuple[int, int, int, int]   # rows j0:j1, columns i0:i1 of the mass grid
    target: Path
    stamp: pd.Timestamp | None = None
    body: dict = field(default_factory=dict)


def latlon_cache(cache_dir: str | Path, source: Source) -> Path:
    """XLAT/XLONG of the whole grid (about 6 MB to download, once), to place a domain."""
    target = Path(cache_dir) / "saag_latlon.nc"
    if not target.exists():
        g, _ = source.read(CONSTANTS, ["XLAT", "XLONG"], (0, GRID["ny"], 0, GRID["nx"]))
        ds = xr.Dataset({"XLAT": (("south_north", "west_east"), g["XLAT"]),
                         "XLONG": (("south_north", "west_east"), g["XLONG"])})
        ds.attrs = {"source": source.describe(), "file": CONSTANTS}
        target.parent.mkdir(parents=True, exist_ok=True)
        tmp = target.with_name(target.name + ".part")
        ds.to_netcdf(tmp, encoding={v: {"zlib": True} for v in ds.data_vars})
        tmp.replace(target)
    return target


def window_for(domain: Domain, lat: np.ndarray, lon: np.ndarray, pad_cells: int = 1) -> tuple[int, int, int, int]:
    """Rows and columns of every cell whose centre is within the domain box widened by one
    cell spacing, plus ``pad_cells``. Errors if the domain is not inside the WRF grid."""
    w, s, e, n = domain.bbox
    dlat = GRID["dy"] / 111_000.0
    dlon = dlat / max(np.cos(np.radians((s + n) / 2)), 0.1)
    inside = (lat >= s - dlat) & (lat <= n + dlat) & (lon >= w - dlon) & (lon <= e + dlon)
    if not inside.any():
        raise ValueError(f"The domain {domain.bbox} is outside the WRF-SAAG grid")
    jj, ii = np.where(inside)
    j0, j1 = int(jj.min()) - pad_cells, int(jj.max()) + 1 + pad_cells
    i0, i1 = int(ii.min()) - pad_cells, int(ii.max()) + 1 + pad_cells
    if j0 < 0 or i0 < 0 or j1 > GRID["ny"] or i1 > GRID["nx"]:
        raise ValueError(f"The domain {domain.bbox} reaches the edge of the WRF-SAAG grid")
    return j0, j1, i0, i1



def window_from_projection(domain: Domain, pad_cells: int = 1) -> tuple[int, int, int, int]:
    """The window of :func:`window_for` computed from the projection alone (no download), for
    planning and estimates; :func:`plan` uses the XLAT/XLONG of the files. The two agree within
    one cell (the grid matches XLAT/XLONG within 2.3 m; the widening differs slightly)."""
    from pyproj import Transformer
    g = GRID
    w, s, e, n = domain.bbox
    t = np.linspace(0.0, 1.0, 33)
    lon = np.concatenate([w + (e - w) * t, np.full(33, e), e - (e - w) * t, np.full(33, w)])
    lat = np.concatenate([np.full(33, s), s + (n - s) * t, np.full(33, n), n - (n - s) * t])
    x, y = Transformer.from_crs("EPSG:4326", crs_proj4(), always_xy=True).transform(lon, lat)
    y0, x0 = grid_xy(np.array(0), np.array(0))
    i0 = int(np.ceil((x.min() - g["dx"] - x0) / g["dx"] - 1e-9)) - pad_cells
    i1 = int(np.floor((x.max() + g["dx"] - x0) / g["dx"] + 1e-9)) + 1 + pad_cells
    j0 = int(np.ceil((y.min() - g["dy"] - y0) / g["dy"] - 1e-9)) - pad_cells
    j1 = int(np.floor((y.max() + g["dy"] - y0) / g["dy"] + 1e-9)) + 1 + pad_cells
    if i1 <= 0 or j1 <= 0 or i0 >= g["nx"] or j0 >= g["ny"]:
        raise ValueError(f"The domain {domain.bbox} is outside the WRF-SAAG grid")
    if j0 < 0 or i0 < 0 or j1 > g["ny"] or i1 > g["nx"]:
        raise ValueError(f"The domain {domain.bbox} reaches the edge of the WRF-SAAG grid")
    return j0, j1, i0, i1


def cell_outlines(window: tuple[int, int, int, int]) -> list[tuple[float, float, list]]:
    """(lat, lon, [(lon, lat) corners]) of each cell of ``window``, for maps."""
    from pyproj import Transformer
    j0, j1, i0, i1 = window
    tr = Transformer.from_crs(crs_proj4(), "EPSG:4326", always_xy=True)
    out = []
    for j in range(j0, j1):
        for i in range(i0, i1):
            y, x = grid_xy(np.array(j), np.array(i))
            cx = [x - GRID["dx"] / 2, x + GRID["dx"] / 2, x + GRID["dx"] / 2, x - GRID["dx"] / 2]
            cy = [y - GRID["dy"] / 2, y - GRID["dy"] / 2, y + GRID["dy"] / 2, y + GRID["dy"] / 2]
            lo, la = tr.transform(cx, cy)
            clo, cla = tr.transform(float(x), float(y))
            out.append((float(cla), float(clo), list(zip(lo, la))))
    return out


def _tag(items) -> str:
    return hashlib.sha1(",".join(map(str, items)).encode()).hexdigest()[:8]


def plan(domain: Domain, start: str, end: str, variables: list[str] | None = None,
         cache_dir: str | Path = ".cache_wrf_saag", source: Source | None = None,
         window: tuple[int, int, int, int] | None = None) -> list[Request]:
    """One request for the static fields and one per hour, from ``start`` 00:00 (needed for
    the first radiation difference) to ``end`` + 1 day 00:00."""
    variables = list(dict.fromkeys(variables or DEFAULT))
    unknown = [v for v in variables if v not in RAW]
    if unknown:
        raise KeyError(f"Not available from WRF-SAAG here: {unknown}. Available: {sorted(RAW)}")
    stamps = pd.date_range(pd.Timestamp(start), pd.Timestamp(end) + pd.Timedelta("1D"), freq=STEP)
    if stamps.empty:
        raise ValueError(f"Empty period {start}..{end}")
    if stamps[0] < FIRST_STAMP or stamps[-1] > LAST_STAMP:
        raise ValueError(f"WRF-SAAG covers {FIRST_STAMP} to {LAST_STAMP} (hourly); asked "
                         f"{stamps[0]} to {stamps[-1]} (the period plus the hour before it)")
    source = source or HttpSource()
    if window is None:
        with xr.open_dataset(latlon_cache(cache_dir, source)) as ll:
            window = window_for(domain, ll["XLAT"].values, ll["XLONG"].values)
    names = sorted({n for v in variables for n in RAW[v]})
    wtag = "_".join(map(str, window))
    vtag = _tag(names)
    cache = Path(cache_dir)
    reqs = [Request("static", CONSTANTS, list(STATIC), window, cache / f"saag_static_{wtag}.nc")]
    reqs += [Request("hour", hourly_path(t), names, window, cache / f"saag_{t:%Y%m%d%H}_{wtag}_{vtag}.nc", t,
                     {"variables": variables}) for t in stamps]
    return reqs


def traffic_mb(requests: list[Request]) -> float:
    """Approximate download of the requests not cached yet (MB): whole chunks are fetched."""
    mb = 0.0
    for r in requests:
        if r.target.exists():
            continue
        j0, j1, i0, i1 = r.window
        nchunks = (len(range(j0 // CHUNK[0], (j1 - 1) // CHUNK[0] + 1))
                   * len(range(i0 // CHUNK[1], (i1 - 1) // CHUNK[1] + 1)))
        mb += nchunks * sum(MB_CHUNK.get(n, MB_CHUNK_DEFAULT) for n in r.names if n not in ("XLAT", "XLONG"))
    return round(mb, 1)


# --------------------------------------------------------------------------- download

def _save(r: Request, fields: dict, attrs: dict) -> None:
    dims = ("south_north", "west_east")
    ds = xr.Dataset({n: (dims, a) for n, a in fields.items()})
    j0, j1, i0, i1 = r.window
    ds = ds.assign_coords(south_north=np.arange(j0, j1), west_east=np.arange(i0, i1))
    ds.attrs = {**attrs, "file": r.path, "window": json.dumps(list(r.window))}
    if r.stamp is not None:
        ds.attrs["stamp"] = str(r.stamp)
    r.target.parent.mkdir(parents=True, exist_ok=True)
    tmp = r.target.with_name(r.target.name + ".part")
    ds.to_netcdf(tmp, encoding={n: {"zlib": True} for n in fields})
    tmp.replace(r.target)


KEEP_ATTRS = ("TITLE", "MAP_PROJ", "TRUELAT1", "TRUELAT2", "STAND_LON", "CEN_LAT", "CEN_LON", "DX", "DY",
              "CU_PHYSICS", "PREC_ACC_DT", "BUCKET_MM", "BUCKET_J", "RADT", "START_DATE", "SIMULATION_START_DATE")


def download(requests: list[Request], source: Source | None = None, workers: int = 2) -> dict:
    """Cut and cache the requests not cached yet (each file written atomically; running again
    downloads only what is missing). Returns what was read and from where."""
    source = source or HttpSource()
    todo = [r for r in requests if not r.target.exists()]
    stats = {"source": source.describe(), "files": len(todo), "seconds": 0.0}
    t0 = time.time()
    if not todo:
        return stats
    def one(r: Request):              # in a worker: read only (HDF5 writes stay in this thread)
        fields, a = source.read(r.path, r.names, r.window)
        bad = {k: (a.get(k), GRID[k.lower()]) for k in ("TRUELAT1", "TRUELAT2", "STAND_LON", "DX", "DY")
               if a.get(k) is None or abs(float(a[k]) - GRID[k.lower()]) > 1e-4}
        if bad:
            raise ValueError(f"{r.path}: not the WRF-SAAG grid (attribute: found, expected) {bad}")
        return fields, a

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, (r, (fields, a)) in enumerate(zip(todo, pool.map(one, todo)), 1):
            _save(r, fields, {k: a[k] for k in KEEP_ATTRS if k in a} | {"source": source.describe()})
            if i % 24 == 0 or i == len(todo):
                log.info("WRF-SAAG %d/%d files (%.0f s)", i, len(todo), time.time() - t0)
    stats["seconds"] = round(time.time() - t0, 1)
    if isinstance(source, HttpSource):
        stats["MB"] = round(source.bytes / 2**20, 1)
    return stats


# --------------------------------------------------------------------------- convert

def from_files(requests: list[Request], start: str | None = None, end: str | None = None) -> base.Fetched:
    """Build the intermediate dataset (native Lambert grid, dims y/x, 2D lat/lon)."""
    static_req = next(r for r in requests if r.kind == "static")
    hours = [r for r in requests if r.kind == "hour"]
    variables = hours[0].body["variables"]
    prov = Provenance(product=PRODUCT)
    prov.config = {"adapter": "wrf_saag", "conventions": base.CONVENTIONS["wrf_saag"], "start": start, "end": end,
                   "window_rows_cols": list(static_req.window), "crs": crs_proj4(), "doi": DOI}
    with xr.open_dataset(static_req.target) as st:
        st = st.load()
        prov.add_input(path=static_req.target)
    raw = []
    for r in hours:
        with xr.open_dataset(r.target) as h:
            raw.append(h.load().expand_dims(time=[r.stamp]))
        prov.add_input(path=r.target)
    attrs = raw[0].attrs
    if int(attrs.get("CU_PHYSICS", 0)) != 0:
        raise ValueError("A cumulus scheme is on (CU_PHYSICS != 0): PREC_ACC_NC would not be the total")
    if float(attrs.get("PREC_ACC_DT", 60)) != 60:
        raise ValueError(f"PREC_ACC_DT = {attrs.get('PREC_ACC_DT')} min: not hourly accumulations")
    bucket_j = float(attrs.get("BUCKET_J", 1e9))
    h = xr.concat(raw, dim="time")
    j = st["south_north"].values
    i = st["west_east"].values
    y, x = grid_xy(j, i)

    def grid(da):
        return da.rename({"south_north": "y", "west_east": "x"}).assign_coords(y=y, x=x).astype("float64")

    out = xr.Dataset()
    if "tas" in variables:
        out["tas"] = grid(h["T2"])
    if "ps" in variables:
        out["ps"] = grid(h["PSFC"])
    if {"huss", "hurs"} & set(variables):
        q = grid(h["Q2"] / (1.0 + h["Q2"]))
        if "huss" in variables:
            out["huss"] = q
        if "hurs" in variables:
            p, t = grid(h["PSFC"]), grid(h["T2"])
            e = q * p / (0.622 + 0.378 * q)
            out["hurs"] = 100.0 * e / saturation_vapour_pressure(t)
            out.attrs["forkairos_hurs_basis"] = ("liquid water (derived by forkairos from Q2 (mixing ratio), PSFC "
                                                 "and T2 with Magnus over water)")
    if {"uas", "vas"} & set(variables):
        ca, sa = grid(st["COSALPHA"]), grid(st["SINALPHA"])
        u, v = grid(h["U10"]), grid(h["V10"])
        out["uas"] = u * ca - v * sa
        out["vas"] = v * ca + u * sa
    for canon, name in (("pr", "PREC_ACC_NC"), ("prsn", "SNOW_ACC_NC")):
        if canon in variables:
            out[canon] = grid(h[name]) / 3600.0                   # mm per hour -> kg m-2 s-1
    for canon, (acc, bucket) in ACCUMULATED_J.items():
        if canon in variables:
            total = grid(h[acc]) + grid(h[bucket]) * bucket_j    # J m-2 since the simulation start
            out[canon] = (total - total.shift(time=1)) / 3600.0  # NaN at the hour before, dropped below
    out["orog"] = grid(st["HGT"])
    out = out.assign_coords(lat=(("y", "x"), st["XLAT"].values.astype("float64")),
                            lon=(("y", "x"), st["XLONG"].values.astype("float64")))
    out = out.isel(time=slice(1, None))                         # the hour before only fed the differences
    if start or end:
        out = base.select_period(out, start, end)
    out = base.require_period(out, start, end, STEP, what=PRODUCT)
    for v in out.data_vars:
        out[v].attrs = {}
    out.x.attrs = {"standard_name": "projection_x_coordinate", "units": "m"}
    out.y.attrs = {"standard_name": "projection_y_coordinate", "units": "m"}
    prov.notes += [
        "WRF-SAAG on its native Lambert grid (4 km); not regridded",
        "tas, ps, huss and wind instantaneous at the stamp; pr, prsn and radiation over the hour ending at it",
        "uas/vas rotated from the grid-relative U10/V10 with COSALPHA/SINALPHA",
        "rsds/rlds from the accumulated ACSWDNB/ACLWDNB with their bucket counters (BUCKET_J "
        f"{bucket_j:g} J m-2), differenced hour by hour",
        f"orog = HGT of {CONSTANTS}",
        f"Read from: {attrs.get('source', '?')}; license {LICENSE}",
    ]
    out = base.clip_small_negatives(out, prov)
    out = base.complete_derived(out)
    out = base.order_dims(out)
    out = schema.finalize(out, product=PRODUCT, crs=crs_proj4(), **{schema.HEIGHTS_ATTR: "2 10"},
                          source="NCAR GDEX d616000 (WRF-SAAG), doi:10.5065/6XQW-ZB02, CC BY 4.0")
    return base.Fetched(out, prov)


def fetch(domain: Domain, start: str, end: str, variables: list[str] | None = None,
          cache_dir: str | Path = ".cache_wrf_saag", source: Source | None = None,
          root: str | Path | None = None, max_mb: float | None = 2000.0) -> base.Fetched:
    """Download (or reuse the cache, or read local files with ``root``) and convert.

    ``max_mb`` stops before downloading more than that (the estimate of :func:`traffic_mb`);
    pass ``None`` to lift the limit. A month of the default variables is about 18 GB of
    transfer, whatever the size of the domain (whole chunks are fetched)."""
    if root is not None:
        source = LocalSource(root)
    source = source or HttpSource()
    reqs = plan(domain, start, end, variables, cache_dir, source)
    need = traffic_mb(reqs)
    if isinstance(source, HttpSource) and max_mb is not None and need > max_mb:
        raise ValueError(f"About {need:.0f} MB to download from NCAR GDEX (limit max_mb={max_mb:.0f}); "
                         "shorten the period, choose fewer variables, or raise max_mb")
    stats = download(reqs, source)
    fetched = from_files(reqs, start=start, end=end)
    fetched.provenance.config["download"] = stats
    return fetched
