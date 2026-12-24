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
from forkairos.adapters import era5, era5_arco, open_meteo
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
    kind: str                          # "open_meteo", "era5_cds", "era5_arco" or "local"
    spacing: float | None              # degrees; None when the grid is not known in advance
    variables: tuple[str, ...]
    default: tuple[str, ...]
    pressure_levels: bool = False
    notes: tuple[str, ...] = field(default_factory=tuple)
    model: str | None = None           # Open-Meteo model or local product spec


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


def local_products() -> list[str]:
    """Built-in product specifications (``forkairos/products/*.yaml``)."""
    folder = resources.files("forkairos.products")
    return sorted(Path(str(p)).stem for p in folder.iterdir() if str(p).endswith(".yaml"))


def planned_cells(provider: Provider, domain: Domain) -> gpd.GeoDataFrame:
    """Cells of the provider grid that a download over ``domain`` will include
    (empty when the grid is not known before reading the file)."""
    if provider.spacing is None:
        return gpd.GeoDataFrame(geometry=[], crs="EPSG:4326")
    d = provider.spacing
    if provider.kind in ("era5_cds", "era5_arco"):
        n, w, s, e = era5.snapped_area(domain)
        lat = np.arange(round(s / d), round(n / d) + 1) * d
        lon = np.arange(round(w / d), round(e / d) + 1) * d
    else:
        lat, lon = open_meteo.grid_nodes(domain, d)
    rows = [{"lat": float(a), "lon": float(b), "geometry": box(b - d / 2, a - d / 2, b + d / 2, a + d / 2)}
            for a in lat for b in lon]
    return gpd.GeoDataFrame(rows, crs="EPSG:4326")


def estimate(provider: Provider, domain: Domain, start: str, end: str,
             pressure_levels: list[int] | None = None) -> dict:
    """Rough size of a download, to show before launching it."""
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
    elif provider.kind == "open_meteo":
        out["requests"] = max(1, math.ceil(cells / 25))
        out["note"] = "Open-Meteo responde en segundos a minutos."
    return out


# --------------------------------------------------------------------------- jobs

STATE_FILE, JOB_FILE, LOG_FILE, RESULT = "status.json", "job.json", "log.txt", "result.nc"


def new_job(work_dir: str | Path, provider: Provider, basin: gpd.GeoDataFrame, name: str,
            buffer_km: float, start: str, end: str, variables: list[str],
            pressure_levels: list[int] | None = None, local_path: str | None = None,
            cache_root: str | Path | None = None, dem_product: str | None = None,
            dem_resolution: float | None = None, dem_only: bool = False) -> Path:
    """Write a job folder (configuration + basin); :func:`launch` runs it.

    ``dem_product`` (a key of :data:`forkairos.dem.PRODUCTS`) also downloads a DEM of the
    domain into ``<job>/dem/``; with ``dem_only`` the job downloads nothing else.
    """
    if dem_only and not dem_product:
        raise ValueError("dem_only needs a dem_product")
    if dem_product and dem_product not in dem.PRODUCTS:
        raise ValueError(f"Unknown DEM product {dem_product!r}")
    stamp = time.strftime("%Y%m%d-%H%M%S")
    what = f"dem-{dem_product}" if dem_only else provider.key.replace(":", "-")
    folder = Path(work_dir) / "jobs" / f"{stamp}_{_slug(name)}_{what}_{uuid.uuid4().hex[:4]}"
    folder.mkdir(parents=True)
    basin.to_file(folder / "basin.gpkg", driver="GPKG")
    cache_root = Path(cache_root or Path.cwd()).resolve()
    job = {"provider": provider.key, "kind": provider.kind, "model": provider.model,
           "label": provider.label, "name": name, "buffer_km": buffer_km,
           "start": start, "end": end, "variables": list(variables),
           "pressure_levels": list(pressure_levels or []), "local_path": local_path,
           "cache": {"era5": str(cache_root / ".cache_era5"),
                     "era5_arco": str(cache_root / ".cache_era5_arco"),
                     "open_meteo": str(cache_root / ".cache_openmeteo")},
           "dem": ({"product": dem_product, "resolution": dem_resolution, "only": bool(dem_only)}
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
    return {"dir": job_dir, **job, **state, "log_tail": tail,
            "result": job_dir / RESULT if (job_dir / RESULT).exists() else None,
            "dem_file": job_dem(job_dir)}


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


def open_result(path: str | Path) -> tuple[xr.Dataset, dict]:
    """A forkairos NetCDF and its provenance (``.json`` next to it, if any)."""
    path = Path(path)
    ds = xr.open_dataset(path).load()
    meta = Path(str(path) + ".json")
    prov = json.loads(meta.read_text(encoding="utf-8")) if meta.exists() else {}
    return ds, prov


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
    for v in list(era5.VARIABLES) + list(open_meteo.VARIABLES):
        try:
            out[v] = vocabulary.get(v).long_name
        except KeyError:
            out[v] = v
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


GRID_OPTIONS = {"native": "Nativa del producto", "cr2met": "CR2MET (0,05°)", "custom": "Otra (°)"}


def export_chm(result: str | Path, lapse: str = "constant", lapse_value: float = 0.0065,
               out_dir: str | Path | None = None, grid: str | float = "native") -> tuple[Path, list[str]]:
    """Write a result of the app as a CHM 1.5 forcing (native grid, CHM scales by itself).

    ``lapse`` gives ``t_lapse_rate`` (needed by CHM's ``Dist_tlapse``): "constant"
    (``lapse_value``, K/m, positive when cooling with height), "levels"
    (:func:`forkairos.scaling.methods.lapse_rate_from_levels`), "product" or "none".
    ``grid``: "native", "cr2met" or a spacing in degrees (centres at (k + 0.5) * spacing):
    resampled with :func:`forkairos.regrid.regrid` (no information added).
    Returns the file and the provenance notes."""
    from forkairos.scaling.methods import lapse_rate_from_levels
    from forkairos.writers import chm

    result = Path(result)
    ds, record = open_result(result)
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
    if grid not in (None, "native"):
        from forkairos import regrid
        g = regrid.GRIDS[grid] if isinstance(grid, str) else regrid.LatLonGrid(float(grid), 0.5, f"{grid}°")
        n0 = ds.sizes["lat"] * ds.sizes["lon"]
        ds = regrid.regrid(ds, g)
        prov.notes.append(
            f"Resampled from {n0} product cells to {ds.sizes['lat']} x {ds.sizes['lon']} cells of the "
            f"{g.label or g.spacing} grid (precipitation conservative, the rest bilinear): no detail added")
    out = Path(out_dir) if out_dir else result.parent / "chm"
    path = chm.write(ds, out / "forcing_chm.nc", prov, **kw)
    return path, prov.notes
