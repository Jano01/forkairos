"""Logic of the forkairos app, without any user interface (so it can be tested).

- Basin: read a vector file (GeoPackage, GeoJSON, zipped shapefile, KML) or a box.
- Providers: what can be downloaded, with its grid, so the cells a download will
  include can be drawn **before** downloading.
- Jobs: each download runs in its own process (:mod:`forkairos.app.runner`) and
  leaves its files in a folder, so a CDS request that waits hours in the queue
  does not block the app and survives closing it.
- DEM: optionally, a job also downloads a DEM of the domain (:mod:`forkairos.dem`),
  first, since it takes seconds; or only the DEM.
- Analysis: cell polygons of a result, basin-weighted series in display units,
  summaries.
"""
from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import unicodedata
import uuid
import zipfile
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
from shapely.geometry import box

from forkairos import dem, vocabulary
from forkairos.adapters import cr2met, ecmwf_open, era5, era5_arco, open_meteo, wrf_saag
from forkairos.domain import Domain

VECTOR_SUFFIXES = (".gpkg", ".geojson", ".json", ".shp", ".kml", ".zip")


# --------------------------------------------------------------------------- basin

def read_basin(path: str | Path) -> gpd.GeoDataFrame:
    """Read a basin from a vector file; a ``.zip`` may hold a shapefile (or any of the
    other formats). Returns the geometries (any CRS, which must be defined)."""
    path = Path(path)
    if path.suffix.lower() == ".zip":
        folder = Path(tempfile.mkdtemp(prefix="forkairos_basin_"))
        with zipfile.ZipFile(path) as z:
            z.extractall(folder)
        inner = [p for p in folder.rglob("*") if p.suffix.lower() in VECTOR_SUFFIXES[:-1]]
        inner.sort(key=lambda p: VECTOR_SUFFIXES.index(p.suffix.lower()))
        if not inner:
            raise ValueError(f"{path.name}: no vector file inside ({', '.join(VECTOR_SUFFIXES[:-1])})")
        path = inner[0]
    gdf = gpd.read_file(path)
    if gdf.empty:
        raise ValueError(f"{path.name} has no geometries")
    if gdf.crs is None:
        raise ValueError(f"{path.name} has no CRS (a shapefile needs its .prj)")
    gdf = gdf[gdf.geometry.notna() & ~gdf.geometry.is_empty]
    return gdf[["geometry"]]


def save_upload(name: str, data: bytes, folder: str | Path) -> Path:
    """Keep an uploaded file (Streamlit gives bytes) under ``folder``."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / Path(name).name
    path.write_bytes(data)
    return path


def basin_from_bbox(bbox: tuple[float, float, float, float], crs: str = "EPSG:4326") -> gpd.GeoDataFrame:
    return gpd.GeoDataFrame(geometry=[box(*bbox)], crs=crs)


def basin_area_km2(gdf: gpd.GeoDataFrame) -> float:
    metric = gdf.to_crs(gdf.estimate_utm_crs()) if gdf.crs.is_geographic else gdf
    return float(metric.union_all().area / 1e6)


def domain_box(domain: Domain) -> gpd.GeoDataFrame:
    """The download box (buffer included), WGS84."""
    return gpd.GeoDataFrame(geometry=[box(*domain.bbox)], crs="EPSG:4326")


# --------------------------------------------------------------------------- providers

@dataclass(frozen=True)
class Provider:
    key: str
    label: str
    kind: str                          # "open_meteo", "era5_cds", "era5_arco", "ecmwf_open", "wrf_saag",
                                       # "cr2met" or "local"
    spacing: float | None              # degrees; None when the grid is not known in advance
    variables: tuple[str, ...]
    default: tuple[str, ...]
    pressure_levels: bool = False
    notes: tuple[str, ...] = field(default_factory=tuple)
    model: str | None = None           # Open-Meteo model, ECMWF resolution or local product spec
    levels: tuple[int, ...] = (850, 800, 750, 700, 650, 600, 550, 500, 450, 400)   # hPa offered


def providers() -> dict[str, Provider]:
    """What the app offers. ERA5 first: the Google ARCO copy (no queue), then the CDS."""
    out = {"era5_arco": Provider(
        "era5_arco", "ERA5 horario (copia ARCO de Google, sin cola)", "era5_arco", era5.GRID,
        tuple(era5_arco.VARIABLES), tuple(era5.DEFAULT), pressure_levels=True,
        notes=("Mismos campos que el CDS, sin cuenta ni cola; ERA5T hasta ~1 semana atrás.",
               "Baja cada hora del globo entero y la recorta: un mes de superficie son ~15 GB y "
               "~10 min; con niveles de presión, ~185 GB más y ~1 h 15 min (medido, dic-2026).",
               "La humedad en niveles se deriva de la específica: no es idéntica a la del CDS.",
               "Necesita numcodecs y requests."))}
    out["era5_cds"] = Provider(
        "era5_cds", "ERA5 horario (Copernicus CDS)", "era5_cds", era5.GRID,
        tuple(era5.VARIABLES), tuple(era5.DEFAULT), pressure_levels=True,
        notes=("Necesita cdsapi y ~/.cdsapirc.",
               "Una petición por mes; hoy cada una espera horas en la cola del CDS.",
               "Incluye onda larga (rlds) y, si se piden, niveles de presión para TopoSCALE."))
    for res, label in (("0p1", "0,1°"), ("0p25", "0,25°")):
        out[f"ecmwf_open:{res}"] = Provider(
            f"ecmwf_open:{res}", f"ECMWF HRES {label} (Open Data, pronóstico oficial)", "ecmwf_open",
            ecmwf_open.RESOLUTIONS[res], tuple(ecmwf_open.VARIABLES), tuple(ecmwf_open.DEFAULT),
            pressure_levels=True, model=res,
            levels=tuple(x for x in ecmwf_open.LEVELS if 400 <= x <= 925),
            notes=(f"Pronóstico HRES de ECMWF, CC BY 4.0, sin cuenta; desde {ecmwf_open.FIRST_DAY[res]}.",
                   "No es reanálisis: une las corridas de 00 y 12 UTC (plazos 3-12 h). Paso de 3 h: "
                   "en MuSA, dt = 10800.",
                   "Nieve (prsn) y nubosidad (clt) solo desde 2025-11-21; altura del modelo desde 2024-12-03.",
                   "Niveles 925, 850, 700, 600, 500 y 400 hPa. Un día con 3 niveles: ~0,45 GB y ~25 s a "
                   "0,1°; ~0,08 GB y ~17 s a 0,25° (medido, dic-2026).",
                   "Necesita eccodes y requests."))
    out["wrf_saag"] = Provider(
        "wrf_saag", "WRF-SAAG 4 km (NCAR, retrospectivo 2000-2021)", "wrf_saag", None,
        tuple(wrf_saag.RAW), tuple(wrf_saag.DEFAULT),
        notes=("Simulación WRF de 4 km sobre Sudamérica (NCAR GDEX, CC BY 4.0), horaria, 2000-2021.",
               "Queda en su grilla Lambert de 4 km; para CHM se remuestrea a una grilla lat-lon al exportar "
               "(precipitación conservativa). No se escala a un DEM (MuSA) en esta versión.",
               "Baja bloques enteros del archivo: ~0,6 GB por día con las variables por defecto, sin importar "
               "el tamaño de la cuenca (~18 GB por mes).",
               "Cuencas en el mismo bloque comparten la descarga: lo ya bajado para una ventana mayor se "
               "recorta sin volver a bajar (ver «forkairos prefetch-wrf»).",
               "Necesita h5py y requests (pip install \"forkairos[saag]\")."))
    for ver in cr2met.VERSIONS:
        out[f"cr2met:{ver}"] = Provider(
            f"cr2met:{ver}", f"CR2MET {ver} (diario, 0,05°, referencia)", "cr2met", cr2met.GRID_STEP,
            tuple(cr2met.AVAILABLE[ver]), ("pr", "txn"), model=ver,
            notes=(("v2.5_best toma cada mes de v2.5, si no de R1, si no de NRT; la versión de cada mes queda "
                    "en la procedencia.",) if ver == "v2.5_best" else ())
            + ("Producto diario de referencia (CR2): se guarda tal cual, en mm/día y °C, sin corrección. "
               "No es un forzante completo para CHM ni MuSA.",
               "La ventana horaria del día no está documentada por CR2MET (pendiente).",
               "Un archivo nacional por mes y variable (10-22 MB)."))
    for name, m in open_meteo.MODELS.items():
        forecast = m.endpoint == open_meteo.FORECAST
        notes = ["Rápido (segundos a minutos); sin onda larga (rlds).",
                 "Datos CC BY 4.0, uso no comercial gratuito."]
        if forecast:
            notes.insert(0, "Pronóstico: solo días recientes y próximos.")
        out[f"openmeteo:{name}"] = Provider(
            f"openmeteo:{name}", m.label, "open_meteo", m.spacing,
            tuple(open_meteo.VARIABLES), tuple(open_meteo.DEFAULT),
            pressure_levels=forecast, notes=tuple(notes), model=name)
    for spec in local_products():
        out[f"local:{spec}"] = Provider(
            f"local:{spec}", f"Archivo local ({spec})", "local", None, (), (),
            notes=("Lee un NetCDF que ya tienes, con la especificación del producto.",), model=spec)
    return out


# Open-Meteo metadata names of the models (they differ from the API model names)
_OM_META = {"era5": "copernicus_era5", "era5_land": "copernicus_era5_land", "ecmwf_ifs025": "ecmwf_ifs025",
            "ecmwf_aifs025_single": "ecmwf_aifs025_single", "gfs025": "ncep_gfs025"}
_OM_START = {"era5": "1940-01-01", "era5_land": "1950-01-01"}
OM_FORECAST_PAST_DAYS = 93     # the forecast API accepts start_date back to today - 93 days (checked 24-dic-2026)


def _json(url: str, timeout: float = 10.0):
    import urllib.request
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return json.load(r)


def _exists(url: str, timeout: float = 10.0) -> bool:
    import urllib.error
    import urllib.request
    try:
        with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=timeout):
            return True
    except urllib.error.HTTPError as exc:
        if exc.code in (403, 404):
            return False
        raise


def ecmwf_last_day(res: str, today: pd.Timestamp, exists=None) -> pd.Timestamp:
    """Last day whose 12 UTC run is published (it ends day D at D+1 00:00)."""
    exists = exists or _exists
    for back in range(0, 4):
        d = today - pd.Timedelta(days=back)
        run = d + pd.Timedelta(hours=12)
        stem = ecmwf_open.candidates(run, ecmwf_open.STEPS[-1], res, "sfc")[0]
        if exists(f"{ecmwf_open.MIRRORS[0]}/{stem}.index"):
            return d
    raise RuntimeError("no recent ECMWF run found")


def availability(provider: Provider, local_path: str | None = None, fetch_json=None,
                 today: pd.Timestamp | None = None, exists=None) -> dict:
    """First and last day with data for ``provider``, asked to the provider when possible.

    Returns ``{"start", "end"}`` (``datetime.date`` or None if unknown), ``"note"`` (Spanish,
    for the app) and ``"live"`` (True if read from the provider now, False if from a rule).
    ARCO and Open-Meteo publish their coverage (small metadata files); the CDS needs an
    account, so its end is the ERA5T rule (about 5 days behind real time, ECMWF), checked
    against ARCO when it answers. A local file is opened to read its time axis.
    """
    fetch_json = fetch_json or _json
    today = pd.Timestamp(today) if today is not None else pd.Timestamp.now(tz="UTC")
    today = (today.tz_localize(None) if today.tzinfo is not None else today).normalize()
    day = lambda v: pd.Timestamp(v).date()
    # last whole day: its last interval ends at 00:00 of the next day, which must exist
    def full(v):
        t = pd.Timestamp(v)
        t = t.tz_localize(None) if t.tzinfo is not None else t
        return (t - pd.Timedelta(days=1)).floor("D").date()
    try:
        if provider.kind in ("era5_arco", "era5_cds"):
            meta = fetch_json(f"{era5_arco.STORE}/.zmetadata")["metadata"][".zattrs"]
            start, stop, stop_t = meta["valid_time_start"], meta["valid_time_stop"], meta["valid_time_stop_era5t"]
            if provider.kind == "era5_arco":
                return {"start": day(start), "end": full(stop_t), "live": True,
                        "note": f"ERA5 definitivo hasta {day(stop)}; después, preliminar (ERA5T)."}
            return {"start": day(start), "end": full(stop_t), "live": True,
                    "note": f"El CDS publica ERA5T unos 5 días atrás; ARCO, su copia, llega a {day(stop_t)}. "
                            f"Definitivo hasta {day(stop)}."}
        if provider.kind == "open_meteo":
            meta = fetch_json(f"https://api.open-meteo.com/data/{_OM_META[provider.model]}/static/meta.json")
            end = pd.Timestamp(meta["data_end_time"], unit="s")
            end = pd.Timestamp(full(end))
            if provider.model in _OM_START:
                return {"start": day(_OM_START[provider.model]), "end": end.date(), "live": True,
                        "note": "Reanálisis: unos 5-6 días de atraso."}
            run = pd.Timestamp(meta["last_run_initialisation_time"], unit="s")
            return {"start": (today - pd.Timedelta(days=OM_FORECAST_PAST_DAYS)).date(), "end": end.date(),
                    "live": True, "note": f"Pronóstico: última corrida {run:%Y-%m-%d %H:%M} UTC; "
                                          f"hacia atrás, {OM_FORECAST_PAST_DAYS} días."}
        if provider.kind == "ecmwf_open":
            last = ecmwf_last_day(provider.model, today, exists)
            return {"start": day(ecmwf_open.FIRST_DAY[provider.model]), "end": last.date(), "live": True,
                    "note": "Archivo de pronósticos HRES; el día de hoy se completa con la corrida de 12 UTC "
                            "(publicada ~19 UTC)."}
        if provider.kind == "cr2met":
            months = cr2met.availability(provider.model, "pr")
            last = pd.Period(months[-1]).end_time.date()
            return {"start": day(months[0] + "-01"), "end": last, "live": True,
                    "note": f"Según el servidor del CR2 ({len(months)} meses de precipitación)."}
        if provider.kind == "local" and local_path:
            with xr.open_dataset(local_path, decode_times=True) as ds:
                tname = next(n for n in ("time", "valid_time", "Time", "t") if n in ds.variables)
                t = pd.to_datetime(ds[tname].values)
            return {"start": t.min().date(), "end": full(t.max()), "live": True,
                    "note": "Según el archivo (último día completo: su último intervalo termina a las 00:00 del día siguiente)."}
    except Exception as exc:   # offline, provider down, unreadable file: fall back to rules
        err = f" (no pude consultarlo: {type(exc).__name__})"
    else:
        err = ""
    if provider.kind == "wrf_saag":
        return {"start": (wrf_saag.FIRST_STAMP + pd.Timedelta(days=1)).date(),
                "end": (wrf_saag.LAST_STAMP - pd.Timedelta(days=1)).date(), "live": False,
                "note": "Archivo cerrado de NCAR GDEX: días completos 2000-01-01 a 2021-12-31 (comprobado dic-2026)."}
    if provider.kind == "cr2met":
        return {"start": day(cr2met.FIRST_MONTH[provider.model] + "-01"), "end": None, "live": False,
                "note": "Primer mes según el servidor (dic-2026); el último, según la versión." + err}
    if provider.kind in ("era5_arco", "era5_cds"):
        return {"start": day("1940-01-01"), "end": (today - pd.Timedelta(days=6)).date(), "live": False,
                "note": "ERA5T llega unos 5-6 días atrás." + err}
    if provider.kind == "ecmwf_open":
        return {"start": day(ecmwf_open.FIRST_DAY[provider.model]), "end": (today - pd.Timedelta(days=1)).date(),
                "live": False, "note": "Archivo de pronósticos HRES, hasta ayer." + err}
    if provider.kind == "open_meteo" and provider.model in _OM_START:
        return {"start": day(_OM_START[provider.model]), "end": (today - pd.Timedelta(days=6)).date(),
                "live": False, "note": "Reanálisis: unos 5-6 días de atraso." + err}
    if provider.kind == "open_meteo":
        return {"start": (today - pd.Timedelta(days=OM_FORECAST_PAST_DAYS)).date(),
                "end": (today + pd.Timedelta(days=7)).date(), "live": False,
                "note": "Pronóstico: unos 7-16 días hacia adelante según el modelo." + err}
    return {"start": None, "end": None, "live": False, "note": "Indica el archivo para ver su período." + err}


def local_products() -> list[str]:
    """Built-in product specifications (``forkairos/products/*.yaml``)."""
    folder = resources.files("forkairos.products")
    return sorted(Path(str(p)).stem for p in folder.iterdir() if str(p).endswith(".yaml"))


def planned_cells(provider: Provider, domain: Domain) -> gpd.GeoDataFrame:
    """Cells of the provider grid that a download over ``domain`` will include
    (empty when the grid is not known before reading the file)."""
    if provider.kind == "wrf_saag":
        try:
            cells = wrf_saag.cell_outlines(wrf_saag.window_from_projection(domain))
        except ValueError:
            return gpd.GeoDataFrame(geometry=[], crs="EPSG:4326")
        from shapely.geometry import Polygon
        return gpd.GeoDataFrame([{"lat": a, "lon": b, "geometry": Polygon(c)} for a, b, c in cells], crs="EPSG:4326")
    if provider.spacing is None:
        return gpd.GeoDataFrame(geometry=[], crs="EPSG:4326")
    d = provider.spacing
    if provider.kind == "cr2met":
        w, s_, e, n = cr2met._box(domain)
        lat = np.round(np.arange(s_ + d / 2, n, d), 6)
        lon = np.round(np.arange(w + d / 2, e, d), 6)
        rows = [{"lat": float(a), "lon": float(b), "geometry": box(b - d / 2, a - d / 2, b + d / 2, a + d / 2)}
                for a in lat for b in lon]
        return gpd.GeoDataFrame(rows, crs="EPSG:4326")
    if provider.kind in ("era5_cds", "era5_arco"):
        n, w, s, e = era5.snapped_area(domain)
        lat = np.arange(round(s / d), round(n / d) + 1) * d
        lon = np.arange(round(w / d), round(e / d) + 1) * d
    elif provider.kind == "ecmwf_open":
        n, w, s, e = ecmwf_open.snapped_area(domain, d)
        lat = np.round(np.arange(round(s / d), round(n / d) + 1) * d, 6)
        lon = np.round(np.arange(round(w / d), round(e / d) + 1) * d, 6)
    else:
        lat, lon = open_meteo.grid_nodes(domain, d)
    rows = [{"lat": float(a), "lon": float(b), "geometry": box(b - d / 2, a - d / 2, b + d / 2, a + d / 2)}
            for a in lat for b in lon]
    return gpd.GeoDataFrame(rows, crs="EPSG:4326")


def estimate(provider: Provider, domain: Domain, start: str, end: str,
             pressure_levels: list[int] | None = None, cache_root: str | Path | None = None) -> dict:
    """Rough size of a download, to show before launching it (what the cache under
    ``cache_root`` already has, or can give from a larger window, is not counted for WRF-SAAG)."""
    days = pd.date_range(start, end, freq="D")
    months = len({(d.year, d.month) for d in days})
    cells = len(planned_cells(provider, domain))
    out = {"days": len(days), "hours": 24 * len(days), "cells": cells}
    if provider.kind == "era5_cds":
        out["requests"] = months * (2 if pressure_levels else 1) + 1
        out["note"] = "Cada petición del CDS espera hoy del orden de horas en cola (dic-2026)."
    elif provider.kind == "era5_arco":
        reqs = era5_arco.plan(domain, start, end, None, Path(".cache_era5_arco"), pressure_levels)
        out["traffic_gb"] = round(era5_arco.traffic_gb(reqs), 1)
        out["note"] = ("Descarga el globo completo de cada hora y lo recorta; el tiempo depende "
                       "de tu conexión (25-40 MB/s medidos, dic-2026).")
    elif provider.kind == "ecmwf_open":
        try:
            reqs = ecmwf_open.plan(domain, start, end, None, Path(".cache_ecmwf_open"), pressure_levels,
                                   provider.model)
            out["traffic_gb"] = round(ecmwf_open.traffic_gb(reqs), 1)
        except ValueError as exc:       # dates or levels the archive does not have
            out["error"] = str(exc)
        out["hours"] = 8 * len(days)
        out["note"] = "Baja solo los campos pedidos de cada archivo global (~25 s por día a 0,1°)."
    elif provider.kind == "wrf_saag":
        try:
            reqs = wrf_saag.plan(domain, start, end, None,
                                 Path(cache_root or default_cache_root()) / ".cache_wrf_saag",
                                 window=wrf_saag.window_from_projection(domain))
            out["traffic_gb"] = round(wrf_saag.traffic_mb(reqs) / 1024, 1)
        except (ValueError, KeyError) as exc:
            out["error"] = str(exc)
        out["note"] = ("Baja bloques enteros de cada archivo horario de NCAR: el volumen no baja con una cuenca "
                       "más chica (~6 min por día, medido dic-2026).")
    elif provider.kind == "cr2met":
        out["hours"] = 0
        out["requests"] = months * 2
        out["traffic_gb"] = round(months * 2 * 16 / 1024, 2)
        out["note"] = "Un archivo nacional por mes y variable; se recorta y se guarda en caché."
    elif provider.kind == "open_meteo":
        out["requests"] = max(1, math.ceil(cells / 25))
        out["note"] = "Open-Meteo responde en segundos a minutos."
    return out


# --------------------------------------------------------------------------- jobs

STATE_FILE, JOB_FILE, LOG_FILE, RESULT = "status.json", "job.json", "log.txt", "result.nc"


def default_cache_root() -> Path:
    """``$FORKAIROS_CACHE`` if set (a cache shared by several studies), else the current folder."""
    return Path(os.environ.get("FORKAIROS_CACHE") or Path.cwd())


def new_job(work_dir: str | Path, provider: Provider, basin: gpd.GeoDataFrame, name: str,
            buffer_km: float, start: str, end: str, variables: list[str],
            pressure_levels: list[int] | None = None, local_path: str | None = None,
            cache_root: str | Path | None = None, dem_product: str | None = None,
            dem_resolution: float | None = None, dem_only: bool = False,
            dem_missing_sea: bool = False, max_mb: float | None = 2000.0, humidity: str = "error",
            workers: int | None = None, negative_humidity: str = "error", max_gap_h: int = 3) -> Path:
    """Write a job folder (configuration + basin); :func:`launch` runs it.

    ``dem_product`` (a key of :data:`forkairos.dem.PRODUCTS`) also downloads a DEM of the
    domain into ``<job>/dem/``; with ``dem_only`` the job downloads nothing else. A tile
    absent at the provider stops the DEM unless ``dem_missing_sea`` confirms it is ocean.
    ``max_mb`` limits a WRF-SAAG download (None: the user confirmed the estimate).
    ``humidity`` (:data:`HUMIDITY_OPTIONS`): with "clip" or "preserve" the result keeps ``hurs``
    above 105 % as the product gives it (a warning instead of an error); with "clip" exports then
    limit it to 100 %, with "preserve" they keep it.
    ``negative_humidity`` (:data:`NEGATIVE_HUMIDITY_OPTIONS`) and ``max_gap_h``: what a WRF-SAAG
    job does with a negative ``Q2`` (:func:`forkairos.adapters.wrf_saag.from_files`).
    ``workers``: simultaneous requests of a WRF-SAAG download (default
    :data:`forkairos.adapters.wrf_saag.DEFAULT_WORKERS`, at most ``MAX_STREAMS``).
    ``cache_root``: where the ``.cache_*`` folders are (default: ``$FORKAIROS_CACHE``, else the
    current folder); one cache can serve several studies and jobs at once.
    """
    workers = int(workers or wrf_saag.DEFAULT_WORKERS)
    if not 1 <= workers <= wrf_saag.MAX_STREAMS:
        raise ValueError(f"workers must be 1 to {wrf_saag.MAX_STREAMS} (NCAR GDEX limit per user)")
    from forkairos.humidity import check_negative_policy, check_policy
    check_policy(humidity)
    check_negative_policy(negative_humidity)
    if int(max_gap_h) < 1:
        raise ValueError("max_gap_h must be at least 1 hour")
    if dem_only and not dem_product:
        raise ValueError("dem_only needs a dem_product")
    if dem_product and dem_product not in dem.PRODUCTS:
        raise ValueError(f"Unknown DEM product {dem_product!r}")
    stamp = time.strftime("%Y%m%d-%H%M%S")
    what = f"dem-{dem_product}" if dem_only else provider.key.replace(":", "-")
    folder = Path(work_dir) / "jobs" / f"{stamp}_{_slug(name)}_{what}_{uuid.uuid4().hex[:4]}"
    folder.mkdir(parents=True)
    basin.to_file(folder / "basin.gpkg", driver="GPKG")
    cache_root = Path(cache_root or default_cache_root()).resolve()
    job = {"provider": provider.key, "kind": provider.kind, "model": provider.model,
           "label": provider.label, "name": name, "buffer_km": buffer_km,
           "start": start, "end": end, "variables": list(variables),
           "pressure_levels": list(pressure_levels or []), "local_path": local_path,
           "cache": {"era5": str(cache_root / ".cache_era5"),
                     "era5_arco": str(cache_root / ".cache_era5_arco"),
                     "ecmwf_open": str(cache_root / ".cache_ecmwf_open"),
                     "open_meteo": str(cache_root / ".cache_openmeteo"),
                     "wrf_saag": str(cache_root / ".cache_wrf_saag"),
                     "cr2met": str(cache_root / ".cache_cr2met")},
           "max_mb": max_mb, "humidity": humidity, "workers": workers,
           "negative_humidity": negative_humidity, "max_gap_h": int(max_gap_h),
           "dem": ({"product": dem_product, "resolution": dem_resolution, "only": bool(dem_only),
                    "missing_tiles": "sea" if dem_missing_sea else "error"}
                   if dem_product else None),
           "created": time.strftime("%Y-%m-%d %H:%M:%S")}
    (folder / JOB_FILE).write_text(json.dumps(job, indent=2, ensure_ascii=False), encoding="utf-8")
    write_state(folder, "queued")
    return folder


def launch(job_dir: str | Path) -> int:
    """Start the job in its own process (detached from the app). Returns the pid."""
    job_dir = Path(job_dir)
    env = dict(os.environ)
    src = str(Path(__file__).resolve().parents[2])          # .../src, if not installed
    env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
    env["PYTHONIOENCODING"] = "utf-8"
    kw = {}
    if os.name == "nt":
        kw["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
    else:
        kw["start_new_session"] = True
    with open(job_dir / LOG_FILE, "ab") as log:
        p = subprocess.Popen([sys.executable, "-m", "forkairos.app.runner", str(job_dir)],
                             stdout=log, stderr=subprocess.STDOUT, env=env, **kw)
    write_state(job_dir, "running", pid=p.pid)
    return p.pid


def write_state(job_dir: str | Path, state: str, **extra) -> None:
    path = Path(job_dir) / STATE_FILE
    old = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    old.update(extra, state=state, updated=time.strftime("%Y-%m-%d %H:%M:%S"))
    path.write_text(json.dumps(old, indent=2, ensure_ascii=False), encoding="utf-8")


def _alive(pid: int | None) -> bool:
    if not pid:
        return False
    try:
        import psutil
        return psutil.pid_exists(pid) and psutil.Process(pid).status() != psutil.STATUS_ZOMBIE
    except ImportError:
        return True                        # cannot tell: trust the status file
    except Exception:
        return False


def _runner(job_dir: Path, pid: int | None):
    """The process of this job's runner, or None (gone, or the pid now belongs to another program)."""
    import psutil
    if not pid or not psutil.pid_exists(pid):
        return None
    p = psutil.Process(pid)
    try:
        cmd = " ".join(p.cmdline())
    except (psutil.AccessDenied, psutil.ZombieProcess):
        return None
    return p if "forkairos.app.runner" in cmd and job_dir.name in cmd else None


def cancel(job_dir: str | Path, timeout: float = 10.0) -> bool:
    """Stop a running job. What was downloaded stays in the cache (each file is written
    whole or not at all), so :func:`resume` goes on from there. Returns False if the job
    was not running."""
    job_dir = Path(job_dir)
    state = json.loads((job_dir / STATE_FILE).read_text(encoding="utf-8"))
    if state.get("state") != "running":
        return False
    p = _runner(job_dir, state.get("pid"))
    if p is not None:
        import psutil
        procs = [*p.children(recursive=True), p]
        for q in procs:
            try:
                q.terminate()
            except psutil.NoSuchProcess:
                pass
        _, alive = psutil.wait_procs(procs, timeout=timeout)
        for q in alive:
            q.kill()
    with open(job_dir / LOG_FILE, "a", encoding="utf-8") as log:
        log.write(f"[forkairos] cancelled {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    write_state(job_dir, "cancelled", pid=None)
    return True


def resume(job_dir: str | Path) -> int:
    """Launch again a cancelled, interrupted or failed job: it downloads only what is
    not cached yet. Returns the new pid."""
    job_dir = Path(job_dir)
    state = read_job(job_dir)["state"]
    if state not in ("cancelled", "lost", "failed"):
        raise ValueError(f"Only a cancelled, interrupted or failed job can be resumed (this one is {state})")
    write_state(job_dir, "queued", error=None)
    return launch(job_dir)


def read_job(job_dir: str | Path) -> dict:
    """Configuration and state of a job. A job marked running whose process is gone
    is reported as ``lost`` (closed computer, killed process)."""
    job_dir = Path(job_dir)
    job = json.loads((job_dir / JOB_FILE).read_text(encoding="utf-8"))
    state = json.loads((job_dir / STATE_FILE).read_text(encoding="utf-8"))
    if state["state"] == "running" and not _alive(state.get("pid")):
        state["state"] = "lost"
    log = job_dir / LOG_FILE
    tail = log.read_text(encoding="utf-8", errors="replace").splitlines()[-15:] if log.exists() else []
    text = log.read_text(encoding="utf-8", errors="replace") if log.exists() else ""
    return {"dir": job_dir, **job, **state, "log_tail": tail,
            "result": job_dir / RESULT if (job_dir / RESULT).exists() else None,
            "dem_file": job_dem(job_dir),
            "progress": progress(text) if state["state"] in ("running", "lost", "failed", "cancelled") else None}


_PROGRESS = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)[,.]\d+ INFO (ARCO-ERA5|CDS|ECMWF|WRF-SAAG) (\d+)/(\d+) "
                       r"\S+[^(\n]* \((\d+) s\)",
                       re.MULTILINE)


def progress(log_text: str, now: float | None = None) -> dict | None:
    """Download progress from the adapters' log lines (``ARCO-ERA5 i/n file (t s)``, ``CDS ...``).

    ``fraction`` counts the parts still to download when the job started (the cached
    ones are not in ``n``). The time left extrapolates the median pace of the last parts
    (robust to the computer sleeping); with ARCO every day has the same cost, so it is a
    fair estimate; with the CDS each request waits in a queue of its own, so it is rough.
    """
    found = _PROGRESS.findall(log_text)
    if not found:
        return None
    stamp, source, i, n, elapsed = found[-1]
    i, n, elapsed = int(i), int(n), float(elapsed)
    at = time.mktime(time.strptime(stamp, "%Y-%m-%d %H:%M:%S"))
    now = time.time() if now is None else now
    # pace: mean time per part over the last parts of this run, without pauses (the computer
    # asleep: steps over 10 times the median); the mean since the start if too few parts
    run = [(int(k), float(t)) for _, src, k, m, t in found if src == source and int(m) == n]
    run = run[-21:]
    steps = sorted((t1 - t0) / (k1 - k0) for (k0, t0), (k1, t1) in zip(run, run[1:]) if k1 > k0)
    if len(steps) >= 4:
        typical = steps[len(steps) // 2]
        kept = [x for x in steps if x <= 10 * typical]      # drop pauses, keep the mix of parts
        pace = sum(kept) / len(kept)
    else:
        pace = elapsed / i if i else None
    left = max(0.0, at + pace * (n - i) - now) if pace else None
    return {"source": source, "done": i, "total": n, "fraction": i / n if n else 1.0,
            "elapsed_s": elapsed, "pace_s": pace, "left_s": left,
            "finish": time.strftime("%Y-%m-%d %H:%M", time.localtime(now + left)) if left is not None else None}


def duration_text(seconds: float | None) -> str:
    """Readable duration in Spanish: '~45 s', '~12 min', '~3 h 20 min', '~2 días 4 h'."""
    if seconds is None:
        return "?"
    s = int(round(seconds))
    if s < 90:
        return f"~{s} s"
    m = s // 60
    if m < 90:
        return f"~{m} min"
    h, m = divmod(m, 60)
    if h < 48:
        return f"~{h} h {m:02d} min" if m else f"~{h} h"
    d, h = divmod(h, 24)
    return f"~{d} días {h} h" if h else f"~{d} días"


def list_jobs(work_dir: str | Path) -> list[dict]:
    folder = Path(work_dir) / "jobs"
    if not folder.exists():
        return []
    out = []
    for d in sorted(folder.iterdir(), reverse=True):
        if (d / JOB_FILE).exists() and (d / STATE_FILE).exists():
            try:
                out.append(read_job(d))
            except (OSError, ValueError):
                continue
    return out


# --------------------------------------------------------------------------- DEM

DEM_DIR = "dem"


def dem_options() -> dict[str, str]:
    """Choices for the DEM selector: none, or a product of :mod:`forkairos.dem`."""
    out = {"none": "Sin DEM"}
    out.update({k: f"{p.label} ({int(p.resolution_m)} m, {p.surface})" for k, p in dem.PRODUCTS.items()})
    return out


def dem_notes(key: str) -> list[str]:
    """What to know before choosing a DEM product (Spanish, for the app)."""
    if key not in dem.PRODUCTS:
        return []
    p = dem.PRODUCTS[key]
    kind = ("Modelo de superficie (DSM): incluye vegetación y edificios; en bosque, el terreno "
            "queda a la altura del dosel." if p.surface == "DSM" else
            "Modelo de terreno (DEM), del radar SRTM de febrero de 2000 reprocesado.")
    where = ("AWS Open Data, sin cuenta." if p.token_collection is None else
             "Microsoft Planetary Computer, sin cuenta (token anónimo).")
    return [kind, f"Alturas sobre el geoide {p.vertical_datum}, como los forzantes. {where}",
            f"Citar doi:{p.doi}."]


def job_dem(job_dir: str | Path) -> Path | None:
    """The DEM GeoTIFF a job downloaded, if any."""
    files = sorted((Path(job_dir) / DEM_DIR).glob("*.tif"))
    return files[0] if files else None


def dem_summary(path: str | Path) -> dict:
    """Size, spacing and altitude range of a DEM file."""
    import rasterio
    with rasterio.open(path) as f:
        z = f.read(1, masked=True).astype("float64").filled(np.nan)
        return {"crs": f.crs.to_string(), "resolution_m": float(f.res[0]), "shape": z.shape,
                "min": float(np.nanmin(z)), "max": float(np.nanmax(z)), "mean": float(np.nanmean(z)),
                "empty": int(np.isnan(z).sum()), "mb": Path(path).stat().st_size / 1e6,
                "product": f.tags().get("product", "")}


def _slug(text: str) -> str:
    """ASCII-only folder name: netCDF4 on Windows cannot write paths with accents."""
    text = unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode()
    keep = "".join(c if c.isalnum() else "_" for c in text.strip().lower())
    return "_".join(p for p in keep.split("_") if p)[:30] or "cuenca"


# --------------------------------------------------------------------------- analysis

# canonical -> (label, display units, convert, how to aggregate in time)
DISPLAY = {
    "tas": ("Temperatura 2 m", "°C", lambda x: x - 273.15, "mean"),
    "tdps": ("Punto de rocío 2 m", "°C", lambda x: x - 273.15, "mean"),
    "ta": ("Temperatura (nivel de presión)", "°C", lambda x: x - 273.15, "mean"),
    "hurs": ("Humedad relativa", "%", None, "mean"),
    "hur": ("Humedad relativa (nivel)", "%", None, "mean"),
    "pr": ("Precipitación", "mm", None, "sum_flux"),
    "prsn": ("Nieve (equivalente en agua)", "mm", None, "sum_flux"),
    "rsds": ("Radiación de onda corta incidente", "W m-2", None, "mean"),
    "rlds": ("Radiación de onda larga incidente", "W m-2", None, "mean"),
    "sfcWind": ("Velocidad del viento 10 m", "m s-1", None, "mean"),
    "uas": ("Viento zonal 10 m", "m s-1", None, "mean"),
    "vas": ("Viento meridional 10 m", "m s-1", None, "mean"),
    "sfcWindDir": ("Dirección del viento 10 m", "°", None, "direction"),
    "ps": ("Presión superficial", "hPa", lambda x: x / 100.0, "mean"),
    "clt": ("Nubosidad", "%", None, "mean"),
    "zg": ("Altura geopotencial", "m", None, "mean"),
}
FREQS = {"Horaria": "h", "Diaria": "D", "Mensual": "MS"}


def open_result(path: str | Path, strict: bool = False) -> tuple[xr.Dataset, dict]:
    """A forkairos NetCDF and its provenance (``.json`` next to it, if any).

    ``strict`` (exports): only an intermediate file of the current format whose record
    corresponds to it (:func:`forkairos.io.open_intermediate`). Otherwise (viewing) any file
    opens, and the problems of its record are in ``provenance["provenance_problems"]``."""
    path = Path(path)
    from forkairos import io, provenance, schema
    if strict:
        ds = io.open_intermediate(path).load()
        problems = []
    else:
        ds = schema.cf_decode(xr.open_dataset(path).load())
        problems = provenance.check(path)
    meta = provenance.record_path(path)
    try:
        prov = json.loads(meta.read_text(encoding="utf-8")) if meta.exists() else {}
    except ValueError:
        prov = {}
    if problems:
        prov["provenance_problems"] = problems
    return ds, prov


def is_reference(ds: xr.Dataset) -> bool:
    """A daily reference product written as it is (CR2MET), not the forcing format."""
    return str(ds.attrs.get("product", "")).startswith("CR2MET")


def is_projected(ds: xr.Dataset) -> bool:
    """A result on a projected grid (dims y/x with a CRS, e.g. WRF-SAAG)."""
    return {"y", "x"} <= set(ds.dims) and bool(ds.attrs.get("crs"))


# CR2MET daily variables: label and how a month aggregates them
REFERENCE_DISPLAY = {"pr": ("Precipitación diaria", "sum"), "tmin": ("Temperatura mínima diaria", "mean"),
                     "tmax": ("Temperatura máxima diaria", "mean"), "tmean": ("Temperatura media diaria", "mean"),
                     "et0": ("Evapotranspiración de referencia", "sum"), "sf": ("Nieve (equivalente en agua)", "sum")}


def time_variables(ds: xr.Dataset) -> list[str]:
    """Variables with a time dimension, known ones first."""
    names = [v for v in ds.data_vars if "time" in ds[v].dims]
    return sorted(names, key=lambda v: (v not in DISPLAY, list(DISPLAY).index(v) if v in DISPLAY else 0, v))


def _spacing(values: np.ndarray) -> float:
    d = np.diff(np.sort(np.asarray(values, dtype=float)))
    return float(np.median(np.abs(d))) if d.size else 0.25


def result_cells(ds: xr.Dataset) -> gpd.GeoDataFrame:
    """Cell polygons (WGS84) of a result on a lat/lon grid, with the altitude and the
    period mean of each time variable. A grid on x/y gives points instead."""
    rows = []
    if "lat" in ds.dims and "lon" in ds.dims:
        dlat, dlon = _spacing(ds["lat"].values), _spacing(ds["lon"].values)
        means = {v: ds[v].mean("time") for v in time_variables(ds) if ds[v].dims[-2:] == ("lat", "lon")
                 and ds[v].ndim == 3}
        for i, a in enumerate(ds["lat"].values):
            for j, b in enumerate(ds["lon"].values):
                row = {"lat": float(a), "lon": float(b),
                       "geometry": box(b - dlon / 2, a - dlat / 2, b + dlon / 2, a + dlat / 2)}
                if "orog" in ds:
                    row["orog"] = float(ds["orog"].values[i, j])
                for v, m in means.items():
                    row[v] = float(m.values[i, j])
                rows.append(row)
        return gpd.GeoDataFrame(rows, crs="EPSG:4326")
    lat, lon = ds["lat"].values.ravel(), ds["lon"].values.ravel()
    orog = ds["orog"].values.ravel() if "orog" in ds else np.full(lat.size, np.nan)
    pts = gpd.points_from_xy(lon, lat)
    return gpd.GeoDataFrame({"lat": lat, "lon": lon, "orog": orog}, geometry=pts, crs="EPSG:4326")


def basin_weights(ds: xr.Dataset, basin: gpd.GeoDataFrame) -> xr.DataArray | None:
    """Share of the basin area falling in each cell (sums to 1), for a lat/lon grid.
    None if the basin does not touch the grid or the grid is not lat/lon."""
    if not ("lat" in ds.dims and "lon" in ds.dims):
        return None
    cells = result_cells(ds)
    crs = basin.estimate_utm_crs() if basin.crs.is_geographic else basin.crs
    shape = basin.to_crs(crs).union_all()
    inter = cells.to_crs(crs).geometry.intersection(shape).area.values
    if inter.sum() <= 0:
        return None
    w = (inter / inter.sum()).reshape(ds.sizes["lat"], ds.sizes["lon"])
    return xr.DataArray(w, coords={"lat": ds["lat"], "lon": ds["lon"]}, dims=("lat", "lon"))


def _spatial(da: xr.DataArray, how: str, weights: xr.DataArray | None, cell: tuple[float, float] | None):
    space = [d for d in da.dims if d not in ("time", "plev")]
    if how == "cell" and cell is not None:
        if "lat" in da.dims:
            return da.sel(lat=cell[0], lon=cell[1], method="nearest")
        return da.isel({space[0]: int(cell[0]), space[1]: int(cell[1])})
    if how == "basin" and weights is not None:
        return (da * weights).sum(("lat", "lon")) / weights.sum()
    return da.mean(space)


def series(ds: xr.Dataset, variable: str, freq: str = "h", how: str = "basin",
           weights: xr.DataArray | None = None, cell: tuple[float, float] | None = None,
           plev: float | None = None) -> pd.Series:
    """Series of ``variable`` in display units, aggregated in space (``how``:
    ``basin`` weighted by basin area, ``mean`` of all cells, ``cell`` one cell) and in
    time (``freq``: ``h``, ``D``, ``MS``).

    Fluxes (``cell_methods: time: mean``) are means over the interval **ending** at
    the stamp, so before resampling each value is moved to the start of its
    interval: the 00:00 value belongs to the previous day. Precipitation is shown as
    the depth (mm) over each period.
    """
    da = ds[variable]
    if is_reference(ds):        # daily values labelled with their day, native units: no shift, no conversion
        s = _spatial(da, how, weights, cell).to_series().astype(float)
        agg = REFERENCE_DISPLAY.get(variable, ("", "mean"))[1]
        if freq not in ("h", "D"):
            s = s.resample(freq).sum(min_count=1) if agg == "sum" else s.resample(freq).mean()
        s.name = variable
        return s
    if "plev" in da.dims:
        da = da.sel(plev=plev if plev is not None else float(da["plev"].max()), method="nearest")
    da = _spatial(da, how, weights, cell)
    s = da.to_series().astype(float)
    label, units, conv, agg = DISPLAY.get(variable, (variable, da.attrs.get("units", ""), None, "mean"))
    if conv is not None:
        s = conv(s)
    flux = ds[variable].attrs.get("cell_methods", "") == "time: mean" or agg == "sum_flux"
    if flux and len(s) > 1:
        dt = pd.Series(s.index).diff().median()
        s.index = s.index - dt
        if agg == "sum_flux":
            s = s * dt.total_seconds()              # kg m-2 s-1 x s = mm over each step
    if agg == "direction":
        rad = np.deg2rad(s)
        u, v = np.sin(rad), np.cos(rad)
        if freq != "h":
            u, v = u.resample(freq).mean(), v.resample(freq).mean()
        s = (np.rad2deg(np.arctan2(u, v)) % 360.0)
    elif freq != "h":
        s = s.resample(freq).sum(min_count=1) if agg == "sum_flux" else s.resample(freq).mean()
    s.name = variable
    return s


def display_info(variable: str, ds: xr.Dataset | None = None) -> tuple[str, str]:
    """(label, units) to show."""
    if ds is not None and is_reference(ds) and variable in ds:
        return REFERENCE_DISPLAY.get(variable, (variable, ""))[0], ds[variable].attrs.get("units", "")
    if variable in DISPLAY:
        return DISPLAY[variable][0], DISPLAY[variable][1]
    units = ds[variable].attrs.get("units", "") if ds is not None and variable in ds else ""
    return variable, units


def summary(ds: xr.Dataset, weights: xr.DataArray | None = None) -> pd.DataFrame:
    """One row per variable (basin-weighted if ``weights``): period mean, min and max
    of the hourly series, and the total for precipitation."""
    rows = []
    how = "basin" if weights is not None else "mean"
    for v in time_variables(ds):
        if "plev" in ds[v].dims:
            continue
        s = series(ds, v, "h", how, weights)
        label, units = display_info(v, ds)
        row = {"variable": v, "nombre": label, "unidad": units,
               "media": s.mean(), "mínimo": s.min(), "máximo": s.max(), "total": np.nan}
        agg = DISPLAY.get(v, ("", "", None, ""))[3]
        if is_reference(ds):
            agg = "reference_sum" if REFERENCE_DISPLAY.get(v, ("", ""))[1] == "sum" else ""
            if agg:
                row["total"] = s.sum()
            rows.append(row)
            continue
        if agg == "sum_flux":                     # daily depths; the total of the period
            daily = s.resample("D").sum(min_count=1)
            row.update({"unidad": "mm/día (total: mm)", "media": daily.mean(), "mínimo": daily.min(),
                        "máximo": daily.max(), "total": s.sum()})
        elif agg == "direction":                  # circular mean; min/max mean nothing here
            rad = np.deg2rad(s)
            row.update({"media": float(np.rad2deg(np.arctan2(np.sin(rad).mean(), np.cos(rad).mean())) % 360),
                        "mínimo": np.nan, "máximo": np.nan})
        rows.append(row)
    return pd.DataFrame(rows).set_index("variable")


def monthly_table(ds: xr.Dataset, weights: xr.DataArray | None = None,
                  variables: tuple[str, ...] = ("tas", "pr", "rsds", "rlds", "hurs", "sfcWind")) -> pd.DataFrame:
    """Monthly means (sums for precipitation) of the main variables, basin-weighted."""
    how = "basin" if weights is not None else "mean"
    cols = {}
    if is_reference(ds):
        variables = tuple(v for v in REFERENCE_DISPLAY if v in ds)
    for v in variables:
        if v in ds and "time" in ds[v].dims:
            label, units = display_info(v, ds)
            cols[f"{v} [{units}]"] = series(ds, v, "MS", how, weights)
    df = pd.DataFrame(cols)
    df.index = df.index.strftime("%Y-%m")
    return df


def variable_catalogue() -> dict[str, str]:
    """canonical -> long name, from the forkairos vocabulary."""
    out = {}
    for v in list(era5.VARIABLES) + list(open_meteo.VARIABLES) + list(wrf_saag.RAW):
        try:
            out[v] = vocabulary.get(v).long_name
        except KeyError:
            out[v] = v
    out.update({"txn": "daily minimum and maximum temperature (CR2MET)", "tmean": "daily mean temperature (CR2MET)",
                "et0": "reference evapotranspiration (CR2MET)", "sf": "snowfall (CR2MET v2.5)",
                "pr": out.get("pr", "precipitation")})
    return out


# --------------------------------------------------------------------------- export

LAPSE_OPTIONS = {
    "constant": "Constante",
    "levels": "Desde los niveles de presión (por hora y celda)",
    "product": "La del producto",
    "none": "Ninguna (CHM con t_no_lapse u otro módulo)",
}


def lapse_options(ds: xr.Dataset) -> list[str]:
    """Lapse-rate choices that the result allows, the recommended one first."""
    out = ["product"] if "tas_lapse_rate" in ds else []
    out.append("constant")
    if {"ta", "zg"} <= set(ds.data_vars) and ds.sizes.get("plev", 0) >= 2:
        out.append("levels")
    return out + ["none"]


def chm_coverage(ds: xr.Dataset, basin: gpd.GeoDataFrame) -> float:
    """Fraction of the basin area inside the rectangle of the cell centres. CHM
    interpolates between the centres (as stations): outside it, it extrapolates."""
    lat, lon = ds["lat"].values, ds["lon"].values
    rect = box(lon.min(), lat.min(), lon.max(), lat.max())
    geo = basin.to_crs("EPSG:4326").geometry.unary_union
    g = gpd.GeoSeries([geo, rect], crs="EPSG:4326")
    g = g.to_crs(g.estimate_utm_crs())
    return float(g.iloc[0].intersection(g.iloc[1]).area / g.iloc[0].area) if g.iloc[0].area else 0.0


def _provenance(record: dict, result: Path):
    from forkairos.provenance import Provenance, ScalingDecision

    prov = Provenance(product=record.get("product", ""), inputs=list(record.get("inputs", [])),
                      config=dict(record.get("config", {})),
                      scaling=[ScalingDecision(**d) for d in record.get("scaling", [])],
                      notes=list(record.get("notes", [])))
    prov.add_input(path=result)
    return prov


HUMIDITY_OPTIONS = {
    "error": "Rechazar humedad sobre la saturación (predeterminado)",
    "clip": "Limitar la humedad relativa a 100 % al preparar el forzante (queda registrado)",
    "preserve": "Conservar los valores del producto, también sobre 100 % (con advertencias)",
}
NEGATIVE_HUMIDITY_OPTIONS = {
    "error": "Rechazar humedad negativa (predeterminado)",
    "clip_zero": "Llevar a cero los valores negativos de Q2",
    "interpolate": "Interpolar en el tiempo los vacíos cortos",
}
RH_BASIS_OPTIONS = {
    "water": "Respecto del agua líquida, como forkairos (predeterminado)",
    "meteoio": "Experimental: convertida a la saturación de MeteoIO (hielo bajo 0 °C); FSM y PBSM3D reciben más vapor",
}
DIRECTION_OPTIONS = {
    "error": "Rechazar (predeterminado)",
    "persist": "Usar la última dirección definida de la celda",
}


def humidity_status(ds: xr.Dataset, record: dict | None = None) -> dict:
    """Humidity above saturation in a result, and the policy its download used."""
    from forkairos.humidity import above_saturation
    out = above_saturation(ds)
    out["download_policy"] = (record or {}).get("config", {}).get("humidity_policy_intermediate", "error")
    return out


GRID_OPTIONS = {"native": "Nativa del producto", "cr2met": "CR2MET (0,05°)", "custom": "Otra (°)"}


def export_chm(result: str | Path, lapse: str = "constant", lapse_value: float = 0.0065,
               out_dir: str | Path | None = None, grid: str | float = "native", humidity: str = "error",
               undefined_direction: str | float = "error", rh_basis: str = "water") -> tuple[Path, list[str]]:
    """Write a result of the app as a CHM 1.5 forcing (native grid, CHM scales by itself).

    ``lapse`` gives ``t_lapse_rate`` (needed by CHM's ``Dist_tlapse``): "constant"
    (``lapse_value``, K/m, positive when cooling with height), "levels"
    (:func:`forkairos.scaling.methods.lapse_rate_from_levels`), "product" or "none".
    ``grid``: "native", "cr2met" or a spacing in degrees (centres at (k + 0.5) * spacing):
    resampled with :func:`forkairos.regrid.regrid` (no information added).
    ``humidity`` and ``undefined_direction`` go to :func:`forkairos.writers.chm.write` (the
    humidity policy is applied after resampling, to the values written). The result is not modified.
    Returns the file and the provenance notes."""
    from forkairos.scaling.methods import lapse_rate_from_levels
    from forkairos.writers import chm

    result = Path(result)
    ds, record = open_result(result, strict=True)
    missing = [v for v in chm.REQUIRED if v not in ds]
    if missing:
        raise ValueError(f"Al resultado le faltan variables que CHM necesita: {missing}")
    prov = _provenance(record, result)
    kw = {}
    if lapse == "levels":
        lr, info = lapse_rate_from_levels(ds["ta"], ds["zg"], ds["orog"])
        lr.attrs = {"standard_name": "air_temperature_lapse_rate", "units": "K m-1",
                    "long_name": "Temperature lapse rate from pressure levels (positive: cooling with height)"}
        ds = ds.assign(tas_lapse_rate=lr)
        prov.notes.append(
            "t_lapse_rate from the two lowest pressure levels above each cell surface, per hour, clipped to "
            f"{info['bounds']} K/m (mean {info['mean']:.4f}; clipped {100 * info['clipped_fraction']:.1f} %; "
            f"fallback {info['fallback']} K/m in {100 * info['fallback_fraction']:.1f} %). Free atmosphere: "
            "no surface inversions")
    elif lapse == "product":
        if "tas_lapse_rate" not in ds:
            raise ValueError("El producto no trae gradiente térmico (tas_lapse_rate)")
    else:
        ds = ds.drop_vars("tas_lapse_rate", errors="ignore")
        if lapse == "constant":
            kw["lapse_rate"] = float(lapse_value)
    ds = ds.drop_vars([v for v in vocabulary.PRESSURE_LEVEL if v in ds], errors="ignore")
    ds = ds.drop_dims("plev", errors="ignore")
    projected = is_projected(ds)
    if projected and grid in (None, "native"):
        raise ValueError("CHM necesita una grilla lat-lon: este resultado está en una grilla proyectada "
                         "(p. ej. WRF-SAAG). Elige la grilla de CR2MET u otra en grados.")
    if grid not in (None, "native"):
        from forkairos import regrid
        g = regrid.GRIDS[grid] if isinstance(grid, str) else regrid.LatLonGrid(float(grid), 0.5, f"{grid}°")
        n0 = int(np.prod([ds.sizes[d] for d in (("y", "x") if projected else ("lat", "lon"))]))
        ds = regrid.regrid(ds, g)
        how = ("precipitation conservative by the exact overlap of the cells in the source projection, the rest "
               "bilinear in the source x/y" if projected else "precipitation conservative, the rest bilinear")
        prov.notes.append(
            f"Resampled from {n0} product cells to {ds.sizes['lat']} x {ds.sizes['lon']} cells of the "
            f"{g.label or g.spacing} grid ({how}): no detail added")
    out = Path(out_dir) if out_dir else result.parent / "chm"
    path = chm.write(ds, out / "forcing_chm.nc", prov, humidity=humidity,
                     undefined_direction=undefined_direction, rh_basis=rh_basis, **kw)
    return path, prov.notes


MUSA_LAPSE = {
    "auto": "Automático (niveles de presión, si no el del producto, si no constante)",
    "pressure_levels": "Desde los niveles de presión (atmósfera libre)",
    "levels_anchored": "Anclada a la superficie (T a 2 m + diferencia que dan los niveles)",
    "constant": "Constante",
}


MUSA_RLDS = {"interpolation": "Sin corrección (interpolación)", "auto": "Altura y cielo visible (TopoSCALE)",
             "sky_view": "Solo cielo visible"}       # the first is the default


def musa_lapse_options(ds: xr.Dataset) -> list[str]:
    """Lapse-rate choices for scaling the temperature, the recommended one first."""
    out = ["auto"]
    if {"ta", "zg"} <= set(ds.data_vars) and ds.sizes.get("plev", 0) >= 2:
        out += ["pressure_levels", "levels_anchored"]
    return out + ["constant"]


def musa_grid(result: str | Path, dem_path: str | Path, resolution_m: float,
              basin: gpd.GeoDataFrame | None = None) -> dict:
    """The MuSA grid: the basin's box in the DEM's CRS, snapped outward to ``resolution_m``.

    The box must leave the DEM's margin (5 km, for the horizon) outside it. ``basin``
    defaults to the job's ``basin.gpkg`` next to the result."""
    import rasterio
    result = Path(result)
    if resolution_m <= 0:
        raise ValueError("La resolución debe ser positiva")
    if basin is None:
        gpkg = result.parent / "basin.gpkg"
        if not gpkg.exists():
            raise ValueError("No encuentro la cuenca del trabajo (basin.gpkg junto al resultado)")
        basin = gpd.read_file(gpkg)
    with rasterio.open(dem_path) as f:
        if f.crs is None or f.crs.is_geographic:
            raise ValueError("El DEM debe estar en un sistema proyectado (metros)")
        crs, ext, dem_res = f.crs.to_string(), f.bounds, float(f.res[0])
    xmin, ymin, xmax, ymax = basin.to_crs(crs).total_bounds
    r = float(resolution_m)
    b = (math.floor(xmin / r) * r, math.floor(ymin / r) * r, math.ceil(xmax / r) * r, math.ceil(ymax / r) * r)
    margin = min(b[0] - ext.left, b[1] - ext.bottom, ext.right - b[2], ext.top - b[3])
    if margin < 0:
        raise ValueError("El DEM no cubre la cuenca: descárgalo con el trabajo o elige otro")
    nx, ny = int(round((b[2] - b[0]) / r)), int(round((b[3] - b[1]) / r))
    return {"crs": crs, "bounds": b, "nx": nx, "ny": ny, "cells": nx * ny, "dem_resolution_m": dem_res,
            "horizon_buffer_m": float(min(5000.0, margin))}


def export_musa(result: str | Path, dem_path: str | Path | None = None, resolution_m: float = 500.0,
                lapse: str = "auto", lapse_value: float = 0.0065, rlds_parameterization: str | None = None,
                freq: str = "MS", out_dir: str | Path | None = None, rlds_method: str = "interpolation",
                chunk_days: int = 31) -> dict:
    """Scale a result of the app to a DEM grid and write it as MuSA forcing (FSM2).

    The grid is the basin's box (:func:`musa_grid`) at ``resolution_m``; the DEM is the
    job's (``<job>/dem/*.tif``) unless ``dem_path`` is given. ``lapse``: "auto",
    "pressure_levels" or "constant" (``lapse_value`` K/m, positive when cooling with
    height). ``rlds_parameterization`` (e.g. "crawford_duchon") is needed when the product
    has no longwave. Writes ``<out>/forcing/*.nc`` (one file per ``freq`` period),
    ``<out>/DEM/DEM.nc``, ``<out>/mask/mask.nc`` (1 where the cell centre is in the
    basin, NaN elsewhere; MuSA's ``nc_maks_path``) and ``<out>/forcing.json`` (provenance); ``out`` defaults to
    ``<job>/musa``. Returns the paths, the dates and step MuSA's config needs, and the notes.

    The scaling is written chunk by chunk to ``<out>/scaled/scaled.nc`` (intermediate format,
    :func:`forkairos.scaling.downscale_to_file`) and the MuSA files are written from it one
    period at a time, so the whole scaled grid is never in memory. ``rlds_method`` is
    :class:`~forkairos.scaling.ScalingOptions`'s ("sky_view" or "interpolation" switch the
    altitude correction of the product longwave off). The memory is set by ``chunk_days``
    (about 1 GB for 31 days of 2852 cells at 500 m, Rio Toro), not by the length of the period.
    """
    from forkairos import io
    from forkairos.scaling import ScalingOptions, Target, downscale_to_file
    from forkairos.writers import musa

    result = Path(result)
    dem_path = Path(dem_path) if dem_path else job_dem(result.parent)
    if dem_path is None or not Path(dem_path).exists():
        raise ValueError("Este trabajo no tiene DEM: descárgalo con el trabajo (opción DEM) o indica uno")
    ds, record = open_result(result, strict=True)
    if is_projected(ds):
        raise ValueError("Escalar al DEM una fuente en grilla proyectada (WRF-SAAG) no está implementado en esta "
                         "versión; exporta a CHM, que remuestrea a una grilla lat-lon")
    missing = [v for v in musa.REQUIRED if v not in ds and v != "rlds"]
    if missing:
        raise ValueError(f"Al resultado le faltan variables que MuSA necesita: {missing}")
    if "rlds" not in ds and not rlds_parameterization:
        raise ValueError("El producto no trae onda larga (rlds): elige una parametrización")
    grid = musa_grid(result, dem_path, resolution_m)
    target = Target.from_dem(str(dem_path), grid["bounds"], float(resolution_m),
                             horizon_buffer_m=grid["horizon_buffer_m"])
    opts = ScalingOptions(model="fsm2", rlds_parameterization=rlds_parameterization,
                          lapse_rate=float(lapse_value) if lapse == "constant" else lapse,
                          fixed_lapse_rate=float(lapse_value), rlds_method=rlds_method,
                          chunk_days=int(chunk_days))
    prov = _provenance(record, result)
    prov.add_input(path=dem_path)
    from forkairos import provenance as _p
    if _p.record_path(dem_path).exists():            # a DEM forkairos downloaded: its record must match
        _p.require(dem_path)
    else:
        prov.notes.append(f"DEM {Path(dem_path).name} has no forkairos provenance record (given by the user); "
                          "its checksums are in the inputs")
    out = Path(out_dir) if out_dir else result.parent / "musa"
    scaled_path, prov = downscale_to_file(ds, target, out / "scaled" / "scaled.nc", opts, provenance=prov)
    with io.open_intermediate(scaled_path) as scaled:
        return _write_musa(scaled, prov, result, grid, out, freq)


def _write_musa(scaled: xr.Dataset, prov, result: Path, grid: dict, out: Path, freq: str) -> dict:
    from forkairos.writers import musa
    dem_file = out / "DEM" / "DEM.nc"
    # mask: cells whose centre is in the basin (MuSA simulates only those)
    basin = gpd.read_file(result.parent / "basin.gpkg").to_crs(grid["crs"]).geometry.union_all()
    xx, yy = np.meshgrid(scaled["x"].values, scaled["y"].values)
    import shapely
    inside = shapely.contains_xy(basin, xx, yy)
    inside_da = xr.DataArray(inside, dims=("y", "x"), coords={"y": scaled["y"], "x": scaled["x"]})
    mask_file = musa.write_mask(inside_da, out / "mask" / "mask.nc", grid["crs"])
    prov.notes.append(f"MuSA mask: {int(inside.sum())} of {inside.size} cells have their centre in the basin "
                      "(nc_maks_path); the forcing covers the whole box")
    files = musa.write(scaled, out / "forcing", prov, freq=freq, dem_path=dem_file, overwrite=True)
    w = prov.config["writer"]
    times = pd.DatetimeIndex(scaled["time"].values)
    return {"forcing_dir": out / "forcing", "files": files, "dem": dem_file, "mask": mask_file,
            "active_cells": int(inside.sum()),
            "provenance": out / "forcing.json", "date_ini": w["date_ini"], "date_end": w["date_end"],
            "dt": int((times[1] - times[0]).total_seconds()) if len(times) > 1 else 3600,
            "grid": grid, "decisions": [(d.variable, d.method) for d in prov.scaling], "notes": prov.notes}
