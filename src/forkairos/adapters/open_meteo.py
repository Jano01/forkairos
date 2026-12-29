"""Open-Meteo (reanalysis archive and forecasts), into the intermediate format.

One adapter for every model, chosen with ``model`` (v0.1 had three nearly
identical classes). What changes from v0.1, and why (checked against the API
on 22-dec-2026):

- **No downscaling by Open-Meteo.** By default the API adjusts each point to a
  90 m DEM, so two points in the same ERA5 cell came back at -15.1 and
  -8.5 degC. Requests use ``elevation=nan``: values are those of the grid cell,
  and the ``elevation`` returned is the cell altitude, used as ``orog``.
  Scaling is then forkairos' job, done once and recorded.
- **Exact grid nodes.** Points are requested at the nodes of the model's
  regular grid with ``cell_selection=nearest``, and the cell coordinates the
  API returns are checked against them (v0.1 stepped from the box edge, E3).
- **Pinned model and endpoint.** The archive's default ``best_match`` mixes
  products (in 2020 it returned ECMWF IFS, not ERA5); the endpoint follows the
  model, not the dates (E4, E7).
- **No longwave.** Open-Meteo has no downwelling longwave; ``terrestrial_radiation``
  is top-of-atmosphere shortwave (E1). Snowfall is not offered either: its
  unit (cm of snow) has an undocumented density.

Terms: free API for non-commercial use; data CC BY 4.0 (attribution required).
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import schema
from forkairos.adapters import base
from forkairos.domain import Domain
from forkairos.provenance import Provenance
from forkairos.units import to_canonical

ARCHIVE = "https://archive-api.open-meteo.com/v1/archive"
FORECAST = "https://api.open-meteo.com/v1/forecast"


@dataclass(frozen=True)
class Model:
    endpoint: str
    spacing: float          # degrees, regular lat-lon grid with nodes at multiples of it
    label: str


MODELS = {
    "era5": Model(ARCHIVE, 0.25, "ERA5 (via Open-Meteo archive)"),
    "era5_land": Model(ARCHIVE, 0.1, "ERA5-Land (via Open-Meteo archive)"),
    "ecmwf_ifs025": Model(FORECAST, 0.25, "ECMWF IFS 0.25 deg forecast (via Open-Meteo)"),
    "ecmwf_aifs025_single": Model(FORECAST, 0.25, "ECMWF AIFS 0.25 deg forecast (via Open-Meteo)"),
    "gfs025": Model(FORECAST, 0.25, "NCEP GFS 0.25 deg forecast (via Open-Meteo)"),
}
# Irregular grids (ECMWF IFS 9 km, GFS seamless) would need scattered-point handling: not offered.

# canonical -> (Open-Meteo hourly name, units as requested, accumulated over the preceding hour)
VARIABLES = {
    "tas": ("temperature_2m", "degC", False),
    "tdps": ("dew_point_2m", "degC", False),
    "hurs": ("relative_humidity_2m", "%", False),
    "pr": ("precipitation", "mm", True),
    "rsds": ("shortwave_radiation", "W m-2", False),   # already a preceding-hour mean
    "sfcWind": ("wind_speed_10m", "m s-1", False),     # with wind_speed_unit=ms
    "sfcWindDir": ("wind_direction_10m", "degree", False),
    "ps": ("surface_pressure", "hPa", False),
    "clt": ("cloud_cover", "%", False),
}
DEFAULT = ["tas", "hurs", "pr", "rsds", "sfcWind", "sfcWindDir", "ps"]

# Models whose relative_humidity_2m was checked over liquid water: against Magnus over water
# from Open-Meteo's own temperature_2m and dew_point_2m (within 0.9 %, the rounding of both to
# 0.1 C) and far from an ice basis (19.6 %), with 73 % of the hours below -10 C. Other models:
# not checked, the basis stays unverified. (verification/README.md, case om_conventions)
HUMIDITY_CHECKED = {"era5": "consistent with its dew point over water, El Yeso 1-6 Jul 2020, checked 29-dic-2026"}


def grid_nodes(domain: Domain, spacing: float) -> tuple[np.ndarray, np.ndarray]:
    """Nodes of the model grid covering the domain box (snapped outwards)."""
    w, s, e, n = domain.bbox
    lat = np.arange(math.floor(s / spacing), math.ceil(n / spacing) + 1) * spacing
    lon = np.arange(math.floor(w / spacing), math.ceil(e / spacing) + 1) * spacing
    return np.round(lat, 6), np.round(lon, 6)


class _Client:
    """Minimal HTTP client: disk cache (reanalysis forever, forecasts for ``forecast_ttl_s``),
    retry with backoff on 429/5xx, and a pause between calls to respect the free tier."""

    def __init__(self, cache_dir: str | Path | None, session=None, pause_s: float = 0.2,
                 forecast_ttl_s: float = 3600.0):
        self.cache = Path(cache_dir) if cache_dir else None
        self.session = session
        self.pause_s = pause_s
        self.forecast_ttl_s = forecast_ttl_s
        self.calls = 0

    def get(self, url: str, params: dict) -> list[dict]:
        key = hashlib.md5((url + json.dumps(params, sort_keys=True)).encode()).hexdigest()
        path = self.cache / f"openmeteo_{key}.json" if self.cache else None
        if path and path.exists():
            fresh = url == ARCHIVE or (time.time() - path.stat().st_mtime) < self.forecast_ttl_s
            if fresh:
                try:
                    return json.loads(path.read_text(encoding="utf-8"))
                except ValueError:          # truncated by an interrupted write (before atomic writes)
                    path.unlink()
        if self.session is None:
            import requests  # optional dependency: pip install "forkairos[openmeteo]"
            self.session = requests.Session()
        for attempt in range(5):
            r = self.session.get(url, params=params, timeout=60)
            self.calls += 1
            if r.status_code == 200:
                break
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            raise RuntimeError(f"Open-Meteo {r.status_code}: {r.text[:300]}")
        else:
            raise RuntimeError(f"Open-Meteo kept failing ({r.status_code})")
        data = r.json()
        data = data if isinstance(data, list) else [data]
        if path:
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_name(path.name + ".part")       # atomic: never a truncated cache entry
            tmp.write_text(json.dumps(data), encoding="utf-8")
            tmp.replace(path)
        time.sleep(self.pause_s)
        return data


def fetch(domain: Domain, start: str, end: str, model: str = "era5", variables: list[str] | None = None,
          cache_dir: str | Path | None = ".cache_openmeteo", batch: int = 25, session=None,
          pressure_levels: list[int] | None = None) -> base.Fetched:
    """Download ``model`` on its grid nodes over ``domain``, hourly, the days ``start``..``end``
    (stamps ``start 01:00 .. end+1 00:00``, see ``base.period_bounds``).

    ``pressure_levels`` (hPa, e.g. ``[700, 600, 500]``) adds ``ta``, ``hur`` and ``zg``
    on those levels, for TopoSCALE-type scaling. Only forecast models have them:
    the archive returns them empty (checked 22-dec-2026).
    """
    if model not in MODELS:
        raise KeyError(f"Model {model!r} not offered. Regular-grid models: {sorted(MODELS)}")
    variables = variables or DEFAULT
    bad = [v for v in variables if v not in VARIABLES]
    if bad:
        hint = " (Open-Meteo has no downwelling longwave)" if "rlds" in bad else ""
        raise KeyError(f"Not available from Open-Meteo: {bad}{hint}. Available: {sorted(VARIABLES)}")
    m = MODELS[model]
    lat, lon = grid_nodes(domain, m.spacing)
    pts = [(a, b) for a in lat for b in lon]
    hourly = [VARIABLES[v][0] for v in variables]
    levels = sorted({int(x) for x in pressure_levels}, reverse=True) if pressure_levels else []
    if levels and m.endpoint == ARCHIVE:
        raise ValueError(f"{model}: the Open-Meteo archive has no pressure levels; "
                         "use a forecast model or ERA5 pressure levels from the CDS (adapters.era5)")
    plev_names = {(v, lv): f"{name}_{lv}hPa" for lv in levels
                  for v, name in (("ta", "temperature"), ("hur", "relative_humidity"), ("zg", "geopotential_height"))}
    hourly += list(plev_names.values())
    client = _Client(cache_dir, session=session)

    prov = Provenance(product=m.label)
    prov.config = {"adapter": "open_meteo", "conventions": base.CONVENTIONS["open_meteo"], "model": model, "endpoint": m.endpoint, "start": start, "end": end,
                   "domain": repr(domain), "grid_spacing_deg": m.spacing, "n_points": len(pts)}
    prov.notes += [
        "Requested with elevation=nan (no Open-Meteo downscaling) and cell_selection=nearest",
        "Open-Meteo data: CC BY 4.0, attribution required; free API for non-commercial use",
        "Accumulated variables are sums or means over the hour ending at the time stamp",
    ]

    records = []
    for i in range(0, len(pts), batch):
        chunk = pts[i:i + batch]
        params = {
            "latitude": ",".join(f"{a:.6f}" for a, _ in chunk),
            "longitude": ",".join(f"{b:.6f}" for _, b in chunk),
            "elevation": ",".join("nan" for _ in chunk),
            "cell_selection": "nearest",
            "hourly": ",".join(hourly),
            "models": model,
            "start_date": pd.Timestamp(start).strftime("%Y-%m-%d"),
            # one more day: the last interval of the period ends at end+1 00:00 (stamped there)
            "end_date": (pd.Timestamp(end) + pd.Timedelta(days=1)).strftime("%Y-%m-%d"),
            "timezone": "GMT",
            "timeformat": "unixtime",
            "wind_speed_unit": "ms",
            "precipitation_unit": "mm",
            "temperature_unit": "celsius",
        }
        answer = client.get(m.endpoint, params)
        if len(answer) != len(chunk):
            raise RuntimeError(f"Open-Meteo returned {len(answer)} locations for {len(chunk)} requested")
        for (qa, qb), obj in zip(chunk, answer):
            ra, rb = float(obj["latitude"]), float(obj["longitude"])
            if abs(ra - qa) > m.spacing / 4 or abs(rb - qb) > m.spacing / 4:
                raise RuntimeError(f"{model}: node ({qa}, {qb}) came back as cell ({ra}, {rb}); "
                                   "the grid is not the assumed regular one")
            records.append((qa, qb, obj))
    prov.add_input(request={"endpoint": m.endpoint, "model": model, "points": len(pts),
                            "hourly": hourly, "start": start, "end": end})

    time_index = pd.to_datetime(records[0][2]["hourly"]["time"], unit="s")
    shape = (len(time_index), lat.size, lon.size)
    arrays = {v: np.full(shape, np.nan) for v in variables}
    plev_arrays = {v: np.full((len(time_index), len(levels), lat.size, lon.size), np.nan) for v in ("ta", "hur", "zg")} \
        if levels else {}
    orog = np.full((lat.size, lon.size), np.nan)
    ilat = {a: k for k, a in enumerate(lat)}
    ilon = {b: k for k, b in enumerate(lon)}
    for qa, qb, obj in records:
        h = obj["hourly"]
        if len(h["time"]) != len(time_index) or h["time"][0] != records[0][2]["hourly"]["time"][0]:
            raise RuntimeError("Locations came back with different time axes")
        for v in variables:
            arrays[v][:, ilat[qa], ilon[qb]] = np.array(h[VARIABLES[v][0]], dtype="float64")
        orog[ilat[qa], ilon[qb]] = float(obj["elevation"])
        for (v, lv), name in plev_names.items():
            plev_arrays[v][:, levels.index(lv), ilat[qa], ilon[qb]] = np.array(h[name], dtype="float64")

    empty = [v for v in variables if np.isnan(arrays[v]).all()]
    empty += [f"{v}@{lv}hPa" for (v, lv) in plev_names
              if np.isnan(plev_arrays[v][:, levels.index(lv)]).all()]
    if empty:
        raise KeyError(f"Open-Meteo model {model!r} returned no data for {empty}"
                       "; request other variables or another model")

    out = xr.Dataset(coords={"time": time_index, "lat": lat.astype("float64"), "lon": lon.astype("float64")})
    for v in variables:
        _, units, accumulated = VARIABLES[v]
        da = xr.DataArray(arrays[v], dims=("time", "lat", "lon"))
        if v == "clt":
            da = da / 100.0
        else:
            da = to_canonical(da, units, interval_s=3600.0 if accumulated else None)
        out[v] = da
    out["orog"] = (("lat", "lon"), orog)
    if levels:
        out = out.assign_coords(plev=("plev", np.array(levels, dtype="float64") * 100.0,
                                      {"standard_name": "air_pressure", "units": "Pa"}))
        dims = ("time", "plev", "lat", "lon")
        out["ta"] = (dims, plev_arrays["ta"] + 273.15)
        # The saturation convention of Open-Meteo's level humidity (per model, and whether
        # Open-Meteo recomputes it) is not documented: kept as given, marked unverified, and
        # the scaling does not use it (decision of 29-dic-2026).
        out["hur"] = (dims, plev_arrays["hur"])
        out.attrs["forkairos_hur_basis"] = f"as given by Open-Meteo for {model} (convention not verified)"
        out["zg"] = (dims, plev_arrays["zg"])
        prov.notes.append(f"Pressure levels {levels} hPa (ta, hur, zg); levels below the model terrain "
                          "are extrapolated by the model; hur as given, convention not verified: not used "
                          "for scaling the humidity")

    if model in HUMIDITY_CHECKED and "hurs" in out:
        out.attrs["forkairos_hurs_basis"] = ("liquid water (Open-Meteo relative_humidity_2m; " + HUMIDITY_CHECKED[model] + ")")
    if "ps" in out:
        prov.notes.append("ps is Open-Meteo's surface_pressure, not the model's own: for ERA5 it was "
                          "2.5-3.5 hPa lower on average (up to 12 hPa) than ERA5 sp from ARCO at the same "
                          "cells and altitudes (El Yeso, 1-6 Jul 2020, checked 29-dic-2026); for ERA5 prefer "
                          "the era5_arco or era5 adapters")
    out = base.select_period(out, start, end)
    out = base.require_period(out, start, end, "1h", what=m.label)
    out = base.clip_small_negatives(out, prov)
    out = base.complete_derived(out)
    out = base.order_dims(out)
    out = schema.finalize(out, product=m.label, **{schema.HEIGHTS_ATTR: "2 10"}, source="Open-Meteo (open-meteo.com), CC BY 4.0")
    prov.notes.append(f"{client.calls} HTTP calls (cache hits not counted)")
    return base.Fetched(out, prov)
