"""forkairos app (Streamlit): basin, provider, downloads, map and time series.

Run with ``forkairos-app`` (or ``streamlit run src/forkairos/app/ui.py``).
"""
from __future__ import annotations

import datetime as dt
import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from forkairos import schema
from forkairos.app import core
from forkairos.domain import Domain

try:
    from PIL import Image
    _ICON = Image.open(Path(__file__).with_name("forkairos.ico"))
except Exception:          # missing file or no Pillow: Streamlit's default icon
    _ICON = None
st.set_page_config(page_title="forkairos", page_icon=_ICON, layout="wide")

BASEMAPS = {
    "Topográfico (OpenTopoMap)": ("white-bg", "https://tile.opentopomap.org/{z}/{x}/{y}.png",
                                  "© OpenStreetMap, SRTM | OpenTopoMap (CC-BY-SA)"),
    "Satélite (Esri)": ("white-bg", "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/"
                        "MapServer/tile/{z}/{y}/{x}", "Esri, Maxar, Earthstar Geographics"),
    "Calles (OpenStreetMap)": ("open-street-map", None, None),
    "Claro (Carto)": ("carto-positron", None, None),
}
STATE_LABEL = {"queued": "en espera", "running": "descargando", "done": "lista",
               "failed": "falló", "lost": "interrumpida", "cancelled": "cancelada"}


# --------------------------------------------------------------------------- helpers

def _zoom(bounds) -> tuple[float, dict]:
    w, s, e, n = bounds
    span = max(e - w, (n - s) * 1.3, 1e-3)
    return float(np.clip(np.log2(360.0 / span) - 0.6, 3, 15)), {"lat": (s + n) / 2, "lon": (w + e) / 2}


def _outline(fig, gdf: gpd.GeoDataFrame, name: str, color: str, width: float = 2.5, dash: bool = False):
    lats, lons = [], []
    for geom in gdf.to_crs("EPSG:4326").geometry:
        polys = getattr(geom, "geoms", [geom])
        for p in polys:
            rings = [p.exterior, *p.interiors] if hasattr(p, "exterior") else [p]
            for r in rings:
                x, y = r.xy
                lons += list(x) + [None]
                lats += list(y) + [None]
    fig.add_trace(go.Scattermapbox(lat=lats, lon=lons, mode="lines", name=name, hoverinfo="skip",
                                   line={"color": color, "width": width}))
    if dash:  # Scattermapbox has no dashes: a lighter, thinner line marks the buffer box
        fig.data[-1].line.width = 1.5


def map_figure(basin, box, planned, result, color_by: str | None, basemap: str) -> go.Figure:
    fig = go.Figure()
    shown = result if result is not None and not result.empty else planned
    if shown is not None and not shown.empty and shown.geom_type.iloc[0] == "Polygon":
        gj = json.loads(shown.to_json())
        if color_by and color_by in shown:
            label, units = core.display_info(color_by)
            z = shown[color_by].values
            conv = core.DISPLAY.get(color_by, (None, None, None, None))[2]
            if conv is not None:
                z = conv(z)
            if core.DISPLAY.get(color_by, ("", "", None, ""))[3] == "sum_flux":
                z = z * 86400.0          # mean flux -> mm per day
                units = "mm/día"
            fig.add_trace(go.Choroplethmapbox(
                geojson=gj, locations=list(range(len(shown))), featureidkey="id", z=z,
                colorscale="Viridis", marker_opacity=0.45, marker_line_width=0.8,
                marker_line_color="white", colorbar={"title": units, "thickness": 12},
                customdata=np.c_[shown["lat"], shown["lon"]],
                hovertemplate=f"{label}: %{{z:.1f}} {units}<br>lat %{{customdata[0]:.3f}}, "
                              "lon %{customdata[1]:.3f}<extra></extra>", name=label))
        else:
            fig.add_trace(go.Choroplethmapbox(
                geojson=gj, locations=list(range(len(shown))), featureidkey="id",
                z=np.zeros(len(shown)), colorscale=[[0, "rgba(80,80,80,0.08)"], [1, "rgba(80,80,80,0.08)"]],
                showscale=False, marker_line_width=1.0, marker_line_color="#444",
                customdata=np.c_[shown["lat"], shown["lon"]],
                hovertemplate="celda lat %{customdata[0]:.3f}, lon %{customdata[1]:.3f}<extra></extra>",
                name="celdas del producto"))
    elif shown is not None and not shown.empty:
        fig.add_trace(go.Scattermapbox(lat=shown["lat"], lon=shown["lon"], mode="markers",
                                       marker={"size": 5, "color": "#444"}, name="celdas"))
    if box is not None:
        _outline(fig, box, "caja de descarga", "#e67e22", dash=True)
    if basin is not None:
        _outline(fig, basin, "cuenca", "#1f4fd1", width=3)
    style, tiles, attribution = BASEMAPS[basemap]
    layers = [{"sourcetype": "raster", "source": [tiles], "below": "traces", "sourceattribution": attribution}] \
        if tiles else []
    bounds = (box if box is not None else basin).to_crs("EPSG:4326").total_bounds
    zoom, center = _zoom(bounds)
    fig.update_layout(mapbox={"style": style, "layers": layers, "zoom": zoom, "center": center},
                      margin={"l": 0, "r": 0, "t": 0, "b": 0}, height=560,
                      legend={"yanchor": "top", "y": 0.99, "xanchor": "left", "x": 0.01,
                              "bgcolor": "rgba(255,255,255,0.8)"})
    return fig


def series_figure(ds, variables, freq, how, weights, cell, plev) -> go.Figure:
    fig = make_subplots(rows=len(variables), cols=1, shared_xaxes=True, vertical_spacing=0.04)
    for i, v in enumerate(variables, start=1):
        s = core.series(ds, v, freq, how, weights, cell, plev)
        label, units = core.display_info(v, ds)
        if core.DISPLAY.get(v, ("", "", None, ""))[3] == "sum_flux":
            unit = {"h": "mm/h", "D": "mm/día", "MS": "mm/mes"}[freq]
            fig.add_trace(go.Bar(x=s.index, y=s.values, name=label, marker_color="#2f7ed8"), row=i, col=1)
        else:
            unit = units
            mode = "markers" if v == "sfcWindDir" else "lines"
            fig.add_trace(go.Scatter(x=s.index, y=s.values, name=label, mode=mode,
                                     line={"width": 1.3}, marker={"size": 3}), row=i, col=1)
        fig.update_yaxes(title_text=f"{v} [{unit}]", row=i, col=1)
    fig.update_layout(height=max(260, 220 * len(variables)), showlegend=False,
                      margin={"l": 10, "r": 10, "t": 10, "b": 10}, hovermode="x unified")
    return fig


# --------------------------------------------------------------------------- sidebar

st.sidebar.title("forkairos")
work = Path(st.sidebar.text_input("Carpeta de trabajo", value=str(Path.cwd() / "outputs" / "app"))).resolve()
cache_root = Path(st.sidebar.text_input(
    "Carpeta de caché", value=str(core.default_cache_root()),
    help="Donde quedan los datos descargados (.cache_*). Se puede compartir entre estudios y descargas "
         "simultáneas: lo ya bajado no se vuelve a bajar. Por omisión, $FORKAIROS_CACHE o la carpeta "
         "actual.")).resolve()
uploads = work / "uploads"

st.sidebar.header("1 · Cuenca")
source = st.sidebar.radio("Origen", ["Archivo", "Ruta en disco", "Caja (bbox)"], horizontal=True,
                          label_visibility="collapsed")
basin, basin_name = None, "cuenca"
try:
    if source == "Archivo":
        up = st.sidebar.file_uploader("GeoPackage, GeoJSON, KML o shapefile en .zip",
                                      type=[s.lstrip(".") for s in core.VECTOR_SUFFIXES])
        if up is not None:
            path = core.save_upload(up.name, up.getvalue(), uploads)
            basin, basin_name = core.read_basin(path), Path(up.name).stem
    elif source == "Ruta en disco":
        p = st.sidebar.text_input("Ruta del archivo vectorial")
        if p:
            basin, basin_name = core.read_basin(p), Path(p).stem
    else:
        c1, c2 = st.sidebar.columns(2)
        crs = st.sidebar.text_input("CRS", value="EPSG:4326")
        default = (-70.25, -33.75, -69.95, -33.45) if crs == "EPSG:4326" else (410000.0, 6281000.0, 420000.0, 6291000.0)
        xmin = c1.number_input("x mín (oeste)", value=default[0], format="%.4f")
        ymin = c2.number_input("y mín (sur)", value=default[1], format="%.4f")
        xmax = c1.number_input("x máx (este)", value=default[2], format="%.4f")
        ymax = c2.number_input("y máx (norte)", value=default[3], format="%.4f")
        if xmax > xmin and ymax > ymin:
            basin, basin_name = core.basin_from_bbox((xmin, ymin, xmax, ymax), crs), "caja"
except Exception as exc:
    st.sidebar.error(f"No pude leer la cuenca: {exc}")
basin_name = st.sidebar.text_input("Nombre", value=basin_name)
buffer_km = st.sidebar.slider("Margen alrededor de la cuenca [km]", 0.0, 30.0, 5.0, 0.5)

st.sidebar.header("2 · Proveedor")
provs = core.providers()
pkey = st.sidebar.selectbox("Producto", list(provs), format_func=lambda k: provs[k].label)
prov = provs[pkey]
for note in prov.notes:
    st.sidebar.caption(note)
local_path = None
if prov.kind == "local":
    local_path = st.sidebar.text_input("NetCDF del producto")

st.sidebar.header("3 · Período y variables")
today = dt.date.today()
default_start = today - dt.timedelta(days=2) if "Pronóstico" in " ".join(prov.notes) else dt.date(2020, 7, 1)
default_end = today + dt.timedelta(days=2) if "Pronóstico" in " ".join(prov.notes) else dt.date(2020, 7, 31)
c1, c2 = st.sidebar.columns(2)
start = c1.date_input("Desde", value=default_start, format="YYYY-MM-DD")
end = c2.date_input("Hasta", value=default_end, format="YYYY-MM-DD")


@st.cache_data(ttl=3600, show_spinner=False)
def _availability(key: str, local_path: str | None) -> dict:
    return core.availability(core.providers()[key], local_path)


avail = _availability(pkey, local_path or None)
if avail["start"] or avail["end"]:
    span = f"{avail['start'] or '?'} → {avail['end'] or '?'}"
    st.sidebar.caption(f"**Datos disponibles: {span}**" + ("" if avail["live"] else " (aprox.)")
                       + f". {avail['note']}")
else:
    st.sidebar.caption(avail["note"])
out_of_range = []
if avail["start"] and start < avail["start"]:
    out_of_range.append(f"empieza antes del primer dato ({avail['start']})")
if avail["end"] and end > avail["end"]:
    out_of_range.append(f"termina después del último dato ({avail['end']})")
if out_of_range:
    st.sidebar.warning("El período " + " y ".join(out_of_range) + ".")
catalogue = core.variable_catalogue()
variables = st.sidebar.multiselect("Variables", list(prov.variables), default=list(prov.default),
                                   format_func=lambda v: f"{v} · {catalogue.get(v, v)}") if prov.variables else []
levels = []
if prov.pressure_levels:
    levels = st.sidebar.multiselect("Niveles de presión [hPa] (TopoSCALE)",
                                    list(prov.levels), default=[])

st.sidebar.header("4 · DEM (opcional)")
dem_opts = core.dem_options()
dem_key = st.sidebar.selectbox("Modelo de elevación", list(dem_opts), format_func=lambda k: dem_opts[k])
dem_res, dem_only, dem_sea = None, False, False
if dem_key != "none":
    for note in core.dem_notes(dem_key):
        st.sidebar.caption(note)
    nominal = int(core.dem.PRODUCTS[dem_key].resolution_m)
    dem_res = float(st.sidebar.number_input("Resolución [m]", min_value=float(nominal), value=float(nominal),
                                            step=float(nominal),
                                            help="La nominal del producto o más gruesa (promedio)."))
    dem_only = st.sidebar.checkbox("Solo el DEM (sin forzante)")
    dem_sea = st.sidebar.checkbox("Las teselas ausentes son mar (lo confirmo)",
                                  help="Sin marcar, una tesela que el proveedor no publica detiene la descarga: "
                                       "puede ser océano, tierra no publicada o un hueco del catálogo. "
                                       "Marcada, se pone a 0 m y queda registrado.")
    st.sidebar.caption("Se guarda en el UTM de la cuenca, con 5 km extra para los horizontes, "
                       "en la carpeta de la descarga.")

domain = None
if basin is not None:
    try:
        domain = Domain(gdf=basin, buffer_km=buffer_km, name=basin_name)
    except Exception as exc:
        st.sidebar.error(f"Dominio inválido: {exc}")

# --------------------------------------------------------------------------- main

st.title("forkairos · forzantes meteorológicas")
if "result" not in st.session_state:
    st.session_state.result = None          # (path, ds, provenance)

tab_map, tab_jobs, tab_series, tab_stats, tab_space = st.tabs(
    ["Mapa", "Descargas", "Series de tiempo", "Análisis", "Exploración espacial"])

ds = st.session_state.result[1] if st.session_state.result else None
weights = None
if ds is not None and basin is not None:
    try:
        weights = core.basin_weights(ds, basin)
    except Exception:
        weights = None

# first: the analysis tab below ends the script with st.stop() in some cases
with tab_space:
    try:
        import matplotlib  # noqa: F401  (forkairos[viz])
        from forkairos.app import spatial
    except ImportError:
        st.info("La exploración espacial necesita matplotlib: pip install \"forkairos[viz]\".")
    else:
        rpath = st.session_state.result[0] if st.session_state.result else None
        rdem = core.job_dem(Path(rpath).parent) if rpath else None
        spatial.render(st, work, basin, rpath, str(rdem) if rdem else None)


with tab_map:
    if basin is None:
        st.info("Carga una cuenca en la barra lateral (archivo, ruta o caja) para verla aquí.")
    else:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Área de la cuenca", f"{core.basin_area_km2(basin):,.1f} km²")
        planned = core.planned_cells(prov, domain) if domain is not None else None
        rcells = core.result_cells(ds) if ds is not None else None
        if domain is not None and start <= end:
            est = core.estimate(prov, domain, str(start), str(end), levels, cache_root=cache_root)
            c2.metric("Celdas a descargar", est["cells"] if (prov.spacing or prov.kind == "wrf_saag")
                      else "según archivo")
            c3.metric("Días", est["days"])
            if "requests" in est:
                c4.metric("Peticiones", est["requests"])
            elif "traffic_gb" in est:
                c4.metric("Tráfico", f"{est['traffic_gb']:,.1f} GB")
            if est.get("error"):
                st.warning(f"Este proveedor no sirve para lo pedido: {est['error']}")
        colorable = ([c for c in ("orog", *core.time_variables(ds)) if rcells is not None and c in rcells]
                     if ds is not None else [])
        m1, m2 = st.columns([1, 1])
        basemap = m1.selectbox("Mapa base", list(BASEMAPS))
        color_by = m2.selectbox("Colorear celdas del resultado por", ["(ninguno)", *colorable],
                                format_func=lambda v: "altura del modelo (orog)" if v == "orog"
                                else core.display_info(v)[0] if v != "(ninguno)" else v) if colorable else None
        fig = map_figure(basin, core.domain_box(domain) if domain is not None else None, planned, rcells,
                         None if color_by in (None, "(ninguno)") else color_by, basemap)
        st.plotly_chart(fig, use_container_width=True)
        if ds is not None:
            st.caption(f"Celdas del resultado cargado: {Path(st.session_state.result[0]).parent.name}. "
                       "Sin resultado, se dibujan las celdas que incluiría la descarga.")
        if planned is not None and prov.spacing and weights is None and ds is None:
            st.caption(f"Grilla de {prov.spacing}° del producto; la caja naranja incluye el margen de "
                       f"{buffer_km} km.")

with tab_jobs:
    st.subheader("Nueva descarga")
    problems = []
    if domain is None:
        problems.append("falta la cuenca")
    if start > end:
        problems.append("el período está al revés")
    if out_of_range and not dem_only:
        problems.append("el período " + " y ".join(out_of_range))
    if not dem_only and prov.kind == "local" and not local_path:
        problems.append("falta la ruta del NetCDF")
    if not dem_only and prov.variables and not variables:
        problems.append("no hay variables elegidas")
    max_mb = 2000.0
    workers = None
    if not dem_only and prov.kind == "wrf_saag":
        workers = int(st.number_input(
            "Solicitudes simultáneas a NCAR", min_value=1, max_value=core.wrf_saag.MAX_STREAMS,
            value=core.wrf_saag.DEFAULT_WORKERS, step=1, key="job_workers",
            help=f"NCAR GDEX permite hasta {core.wrf_saag.MAX_STREAMS} descargas simultáneas por usuario y "
                 "puede bloquear la IP de quien lo sature; cuentan todas las descargas del mismo computador "
                 "o clúster."))
    if not dem_only and prov.kind == "wrf_saag" and domain is not None and start <= end:
        big = core.estimate(prov, domain, str(start), str(end), cache_root=cache_root).get("traffic_gb", 0.0)
        if big > 2:
            if st.checkbox(f"Confirmo descargar ~{big:,.1f} GB desde NCAR GDEX"):
                max_mb = None
            else:
                problems.append(f"WRF-SAAG bajaría ~{big:,.1f} GB: confírmalo o acorta el período")
    negative_humidity, max_gap_h = "error", 3
    if not dem_only and prov.kind == "wrf_saag":
        negative_humidity = st.radio(
            "Humedad negativa (Q2 < 0)", list(core.NEGATIVE_HUMIDITY_OPTIONS),
            format_func=core.NEGATIVE_HUMIDITY_OPTIONS.get, horizontal=True, key="job_negative_humidity",
            help="WRF-SAAG trae Q2 negativo en celdas y horas aisladas. «Rechazar» detiene la descarga. «Cero» "
                 "lo lleva a 0 (humedad nula). «Interpolar» rellena en el tiempo, celda por celda, vacíos de "
                 "pocas horas con valores válidos antes y después; si hay uno más largo, se detiene. La caché "
                 "conserva los valores del producto y cada cambio queda en la procedencia.")
        if negative_humidity == "interpolate":
            max_gap_h = int(st.number_input("Vacío máximo a interpolar (horas)", min_value=1, max_value=24,
                                            value=3, step=1, key="job_max_gap_h"))
    humidity = "error"
    if not dem_only:
        humidity = st.radio(
            "Humedad relativa sobre la saturación", list(core.HUMIDITY_OPTIONS),
            format_func=core.HUMIDITY_OPTIONS.get, horizontal=True, key="job_humidity",
            help="WRF-SAAG puede traer humedad sobresaturada (Q2 sobre la saturación a T2) en horas frías en "
                 "altura. «Rechazar» detiene la descarga si supera 105 %. «Limitar» guarda el resultado con "
                 "los valores del producto (con una advertencia) y los forzantes que prepares desde él la "
                 "limitan a 100 %, recalculando el punto de rocío y la humedad específica. «Conservar» "
                 "mantiene los valores del producto también en los forzantes (CHM 1.5.4 limita a 100 % en "
                 "cada cara después de interpolar). Todo queda en la procedencia.")
    dem_text = f" · DEM {core.dem.PRODUCTS[dem_key].label} a {dem_res:g} m" if dem_key != "none" else ""
    if dem_only:
        st.write(f"**Solo DEM** · {basin_name} (+{buffer_km} km){dem_text}")
    else:
        st.write(f"**{prov.label}** · {basin_name} (+{buffer_km} km) · {start} → {end}"
                 + (f" · niveles {sorted(levels, reverse=True)} hPa" if levels else "") + dem_text)
    if problems:
        st.warning("No se puede descargar: " + ", ".join(problems) + ".")
    elif st.button("Descargar", type="primary"):
        job = core.new_job(work, prov, basin, basin_name, buffer_km, str(start), str(end), variables,
                           levels, local_path, cache_root=cache_root,
                           dem_product=None if dem_key == "none" else dem_key,
                           dem_resolution=dem_res, dem_only=dem_only, dem_missing_sea=dem_sea, max_mb=max_mb,
                           humidity=humidity, workers=workers, negative_humidity=negative_humidity,
                           max_gap_h=max_gap_h)
        core.launch(job)
        st.success(f"Descarga lanzada en segundo plano: {job.name}. Puedes cerrar la app; "
                   "sigue corriendo y el resultado queda en la carpeta de trabajo.")

    st.subheader("Abrir un resultado existente")
    c1, c2 = st.columns([4, 1])
    existing = c1.text_input("NetCDF de forkairos (formato intermedio)", label_visibility="collapsed",
                             placeholder="ruta a un .nc escrito por forkairos")
    if c2.button("Abrir") and existing:
        try:
            st.session_state.result = (existing, *core.open_result(existing))
            st.rerun()
        except Exception as exc:
            st.error(f"No pude abrirlo: {exc}")

    def jobs_panel():
        st.subheader("Descargas")
        jobs = core.list_jobs(work)
        if not jobs:
            st.caption(f"Aún no hay descargas en {work}.")
        for j in jobs:
            state = STATE_LABEL.get(j["state"], j["state"])
            only = (j.get("dem") or {}).get("only")
            what = (f"Solo DEM ({j['dem']['product']})" if only else
                    f"{j['label']} · {j['start']}→{j['end']}" + (f" + DEM {j['dem']['product']}" if j.get("dem") else ""))
            prog = j.get("progress")
            if prog and j["state"] == "running":
                state = f"{state} {prog['fraction']:.0%}"
            title = f"{j['created']} · {what} · {j['name']} · **{state}**"
            with st.expander(title, expanded=j["state"] in ("running", "failed")):
                if prog:
                    unit = "días/meses" if prog["source"] == "CDS" else "partes (un día de superficie o de niveles)"
                    text = (f"{prog['done']:,} de {prog['total']:,} {unit}".replace(",", ".")
                            + f" · {prog['fraction'] * 100:.1f} %".replace(".", ","))
                    if j["state"] == "running":
                        text += (f" · faltan {core.duration_text(prog['left_s'])} (termina ~{prog['finish']})"
                                 f" · {core.duration_text(prog['pace_s'])} por parte")
                    st.progress(min(1.0, prog["fraction"]), text=text)
                    if prog["source"] == "CDS":
                        st.caption("El CDS pone cada petición en cola: el tiempo que falta es solo una estimación.")
                elif j["state"] == "running":
                    st.caption("Sin avance todavía (preparando la descarga, o el DEM).")
                if j.get("error"):
                    st.error(j["error"])
                if j["state"] == "running":
                    if st.button("Cancelar", key=f"cancel-{j['dir']}",
                                 help="Detiene la descarga. Lo ya bajado queda guardado y se puede reanudar."):
                        core.cancel(j["dir"])
                        st.rerun()
                elif j["state"] in ("cancelled", "lost", "failed"):
                    if st.button("Reanudar", key=f"resume-{j['dir']}",
                                 help="Lanza de nuevo la descarga: solo baja lo que falta."):
                        core.resume(j["dir"])
                        st.rerun()
                if j.get("dem_error"):
                    st.warning(f"El DEM falló (el forzante siguió): {j['dem_error']}")
                if j.get("dem_file") is not None:
                    try:
                        info = core.dem_summary(j["dem_file"])
                        st.write(f"**DEM** {info['product']}: {info['shape'][1]} × {info['shape'][0]} celdas de "
                                 f"{info['resolution_m']:g} m ({info['crs']}), {info['min']:,.0f}–{info['max']:,.0f} m "
                                 f"(media {info['mean']:,.0f}), {info['mb']:.1f} MB"
                                 + (f", {info['empty']} celdas vacías" if info["empty"] else ""))
                        st.download_button("Descargar el DEM (GeoTIFF)", Path(j["dem_file"]).read_bytes(),
                                           file_name=Path(j["dem_file"]).name, key=f"dem-{j['dir']}")
                    except Exception as exc:
                        st.warning(f"No pude leer el DEM: {exc}")
                if j["log_tail"]:
                    st.code("\n".join(j["log_tail"]), language=None)
                if j["result"] is not None and st.button("Cargar en el mapa y las series", key=str(j["dir"])):
                    st.session_state.result = (str(j["result"]), *core.open_result(j["result"]))
                    st.rerun()
                st.caption(str(j["dir"]))
        st.button("Actualizar")

    if hasattr(st, "fragment"):
        st.fragment(jobs_panel, run_every=15)()
    else:
        jobs_panel()

with tab_series:
    if ds is None:
        st.info("Carga un resultado (pestaña Descargas) para ver sus series.")
    else:
        tvars = core.time_variables(ds)
        c1, c2, c3 = st.columns([3, 1, 2])
        default_vars = [v for v in ("tas", "pr", "rsds", "rlds") if v in tvars] or tvars[:2]
        chosen = c1.multiselect("Variables", tvars, default=default_vars,
                                format_func=lambda v: f"{v} · {core.display_info(v, ds)[0]}")
        freq = core.FREQS[c2.radio("Paso", list(core.FREQS), index=1)]
        options = {"Media ponderada en la cuenca": "basin", "Media de todas las celdas": "mean",
                   "Una celda": "cell"}
        if weights is None:
            options.pop("Media ponderada en la cuenca")
        how = options[c3.radio("Espacio", list(options))]
        cell, plev = None, None
        if how == "cell":
            cells = core.result_cells(ds)
            idx = st.selectbox("Celda", range(len(cells)), format_func=lambda i: (
                f"lat {cells.lat.iloc[i]:.3f}, lon {cells.lon.iloc[i]:.3f}"
                + (f" · {cells.orog.iloc[i]:.0f} m" if "orog" in cells and np.isfinite(cells.orog.iloc[i]) else "")))
            cell = (float(cells.lat.iloc[idx]), float(cells.lon.iloc[idx]))
        if any("plev" in ds[v].dims for v in chosen):
            plev = st.select_slider("Nivel de presión [hPa]",
                                    options=[int(p / 100) for p in ds["plev"].values]) * 100.0
        t0, t1 = pd.Timestamp(ds["time"].values[0]), pd.Timestamp(ds["time"].values[-1])
        if core.is_reference(ds):
            st.caption(f"Período del resultado: {t0:%Y-%m-%d} → {t1:%Y-%m-%d}, {ds.sizes['time']} días. Valores "
                       "diarios de CR2MET en sus unidades (precipitación en mm/día); la ventana horaria del día "
                       "no está documentada por CR2MET.")
        else:
            st.caption(f"Período del resultado: {t0:%Y-%m-%d %H:%M} → {t1:%Y-%m-%d %H:%M} UTC, "
                       f"{ds.sizes['time']} pasos. Flujos y precipitación: valor del intervalo que termina "
                       "en cada hora, asignado al inicio del intervalo al agregar.")
        if chosen:
            st.plotly_chart(series_figure(ds, chosen, freq, how, weights, cell, plev), use_container_width=True)
            table = pd.concat([core.series(ds, v, freq, how, weights, cell, plev) for v in chosen], axis=1)
            st.download_button("Descargar estas series (CSV)", table.to_csv().encode("utf-8"),
                               file_name=f"forkairos_series_{freq}.csv", mime="text/csv")

with tab_stats:
    if ds is None:
        st.info("Carga un resultado para ver el análisis.")
    else:
        path, _, provenance = st.session_state.result
        if provenance.get("provenance_problems"):
            st.warning("La procedencia de este archivo no le corresponde o falta; se puede ver, pero no "
                       "exportar: " + "; ".join(provenance["provenance_problems"]))
        st.subheader("Resumen del período" + (" (ponderado por la cuenca)" if weights is not None else ""))
        st.dataframe(core.summary(ds, weights).style.format(precision=2, na_rep="–"), use_container_width=True)
        st.subheader("Valores mensuales")
        st.dataframe(core.monthly_table(ds, weights).style.format(precision=2, na_rep="–"),
                     use_container_width=True)
        if weights is not None:
            st.subheader("Peso de cada celda en la cuenca")
            w = weights.to_series().rename("peso").reset_index()
            w = w[w.peso > 0]
            if "orog" in ds:
                w["orog [m]"] = [float(ds["orog"].sel(lat=a, lon=b)) for a, b in zip(w.lat, w.lon)]
            st.dataframe(w.style.format({"peso": "{:.1%}", "lat": "{:.3f}", "lon": "{:.3f}", "orog [m]": "{:.0f}"}),
                         use_container_width=True, hide_index=True)
        reference = core.is_reference(ds)
        if reference:
            comp = (provenance.get("config") or {}).get("composition_by_month")
            st.info("Producto diario de referencia (CR2MET) en su grilla y unidades originales, sin corrección: "
                    "se descarga y exporta tal cual (NetCDF CF, abajo). No es un forzante completo para CHM ni "
                    "MuSA. La ventana horaria del día no está documentada por CR2MET (pendiente).")
            if comp:
                st.caption("Versión de cada mes: " + "; ".join(f"{m}: {', '.join(sorted(set(v.values())))}"
                                                               for m, v in comp.items()))
        else:
            st.subheader("Validación del formato")
            rep = schema.validate(ds, humidity=core.humidity_status(ds, provenance)["download_policy"])
            (st.success if rep.ok else st.error)(str(rep) or "Sin problemas.")
        with st.expander("Procedencia (provenance)"):
            st.json(provenance or {"nota": "Sin archivo .json junto al NetCDF."})
        c1, c2 = st.columns(2)
        c1.download_button("Descargar NetCDF", Path(path).read_bytes(), file_name=Path(path).name)
        meta = Path(str(path) + ".json")
        if meta.exists():
            c2.download_button("Descargar procedencia (.json)", meta.read_bytes(), file_name=meta.name)

        if reference:
            st.stop()
        projected = core.is_projected(ds)
        st.subheader("Exportar a CHM 1.5")
        st.caption("Forzante en la grilla nativa del producto: CHM hace su propio escalamiento (gradientes, "
                   "radiación en terreno, viento). Formato CF como el de SnowDA7.")
        if basin is not None:
            cov = core.chm_coverage(ds, basin)
            if cov < 0.999:
                st.warning(f"Solo el {cov:.0%} de la cuenca queda dentro del rectángulo de los centros de "
                           "celda: CHM extrapolará en el resto. Sube el margen y vuelve a descargar.")
            else:
                st.caption("La cuenca queda completa entre los centros de celda.")
        opts = core.lapse_options(ds)
        e1, e2 = st.columns([2, 1])
        lapse = e1.radio("Gradiente térmico (t_lapse_rate, lo usa Dist_tlapse)", opts,
                         format_func=core.LAPSE_OPTIONS.get, horizontal=False)
        value = e2.number_input("K/m (positivo: enfría con la altura)", value=0.0065, step=0.0005,
                                format="%.4f", disabled=lapse != "constant",
                                help="El forzante HRES-MBCn de Courard trae 0,0063–0,0065 K/m.")
        g1, g2 = st.columns([2, 1])
        grid_keys = [k for k in core.GRID_OPTIONS if not (projected and k == "native")]
        if projected:
            st.caption("Este resultado está en la grilla Lambert de 4 km de WRF-SAAG: CHM necesita una grilla "
                       "lat-lon, así que se remuestrea (precipitación conservativa por solapamiento exacto, el "
                       "resto bilineal). El resultado nativo no cambia.")
        grid_choice = g1.radio("Grilla del forzante", grid_keys, format_func=core.GRID_OPTIONS.get,
                               horizontal=True,
                               help="Remuestrear no agrega detalle: sirve para poner productos en la misma "
                                    "grilla (p. ej. la de CR2MET, antes de corregir sesgo fuera de forkairos) "
                                    "o para dar a CHM más puntos de forzante.")
        spacing = g2.number_input("Paso (°)", value=0.05, min_value=0.005, step=0.01, format="%.3f",
                                  disabled=grid_choice != "custom")
        hum = core.humidity_status(ds, provenance)
        h1, h2 = st.columns(2)
        if hum["above_100"]:
            h1.warning(f"Humedad relativa sobre 100 % en {hum['above_100']:,} valores (máximo "
                       f"{hum['max']:.1f} %; {hum['above_105']:,} sobre 105 %): viene así del producto.")
        chm_humidity = h1.radio("Humedad sobre la saturación", list(core.HUMIDITY_OPTIONS),
                                index=list(core.HUMIDITY_OPTIONS).index(hum["download_policy"]),
                                format_func=core.HUMIDITY_OPTIONS.get, key="chm_humidity")
        chm_basis = h1.radio("Base de la humedad relativa en el forzante", list(core.RH_BASIS_OPTIONS),
                             format_func=core.RH_BASIS_OPTIONS.get, key="chm_rh_basis",
                             help="forkairos guarda la humedad respecto del agua líquida. CHM 1.5.4 la convierte "
                                  "en presión de vapor con MeteoIO, que bajo 0 °C usa la saturación sobre hielo "
                                  "(9,5 % menos a −10 °C). La conversión hace que CHM recupere la presión de vapor "
                                  "del producto en rh_from_obs y Sicart_ilwr; FSM y PBSM3D usan la humedad de la "
                                  "cara respecto del agua, así que ninguna base es exacta para todos los módulos.")
        chm_direction = h2.radio("Dirección del viento indefinida (calma)", list(core.DIRECTION_OPTIONS),
                                 format_func=core.DIRECTION_OPTIONS.get, key="chm_direction",
                                 help="CHM necesita vw_dir en todas partes; una calma no tiene dirección. "
                                      "Los casos quedan contados en la procedencia.")
        if st.button("Escribir forzante CHM", type="primary"):
            try:
                grid = spacing if grid_choice == "custom" else grid_choice
                out, notes = core.export_chm(path, lapse, value, grid=grid, humidity=chm_humidity,
                                             undefined_direction=chm_direction, rh_basis=chm_basis)
                st.session_state.chm_export = (str(out), notes)
            except Exception as exc:
                st.error(f"{type(exc).__name__}: {exc}")
        if st.session_state.get("chm_export") and Path(st.session_state.chm_export[0]).exists() \
                and Path(st.session_state.chm_export[0]).parent.parent == Path(path).parent:
            out, notes = st.session_state.chm_export
            st.success(f"Escrito: {out}")
            for n in notes[-3:]:
                st.caption(n)
            d1, d2 = st.columns(2)
            d1.download_button("Descargar forzante CHM", Path(out).read_bytes(), file_name=Path(out).name)
            d2.download_button("Descargar su procedencia (.json)", Path(out + ".json").read_bytes(),
                               file_name=Path(out).name + ".json")

        st.subheader("Exportar a MuSA (FSM2)")
        st.caption("Escala el resultado al DEM (temperatura, humedad, radiación en terreno, precipitación "
                   "conservando la masa) en el recuadro de la cuenca, y escribe la carpeta de forzantes, "
                   "el DEM y la máscara de la cuenca para MuSA. Cada decisión queda en la procedencia.")
        job_dir = Path(path).parent
        if projected:
            st.info("No disponible para WRF-SAAG en esta versión: escalar una grilla proyectada al DEM no está "
                    "implementado. Usa la exportación a CHM.")
            st.stop()
        dem_file = core.job_dem(job_dir)
        if dem_file is None:
            st.info("Este trabajo no bajó un DEM. Descárgalo con el trabajo (opción DEM) o indica un GeoTIFF "
                    "proyectado (en metros) que cubra la cuenca.")
            typed = st.text_input("Ruta al DEM (GeoTIFF)", key="musa_dem")
            dem_file = Path(typed) if typed and Path(typed).exists() else None
        if not (job_dir / "basin.gpkg").exists():
            st.info("El resultado no está en una carpeta de trabajo (falta basin.gpkg): ábrelo desde la lista "
                    "de trabajos.")
        elif dem_file is not None:
            info = core.dem_summary(dem_file)
            st.caption(f"DEM: {dem_file.name} ({info['resolution_m']:.0f} m, {info['crs']}, "
                       f"{info['min']:.0f}–{info['max']:.0f} m).")
            m1, m2 = st.columns(2)
            res_m = m1.number_input("Resolución de la grilla MuSA (m)", min_value=float(info["resolution_m"]),
                                    value=max(500.0, float(info["resolution_m"])), step=100.0, format="%.0f")
            freq_label = m2.radio("Un archivo por", ["mes", "día"], horizontal=True,
                                  help="MuSA lee todos los .nc de la carpeta, ordenados por nombre.")
            try:
                grid = core.musa_grid(path, dem_file, res_m)
                st.caption(f"Grilla: {grid['nx']} × {grid['ny']} = {grid['cells']:,} celdas de {res_m:.0f} m "
                           f"en {grid['crs']}.")
                if grid["cells"] * ds.sizes["time"] > 2e8:
                    st.warning("Grilla y período grandes: la exportación puede tardar y los archivos pesar varios "
                               "GB. Prueba con menos resolución o un período más corto.")
            except ValueError as exc:
                grid = None
                st.error(str(exc))
            lopts = core.musa_lapse_options(ds)
            l1, l2 = st.columns([2, 1])
            mlapse = l1.radio("Gradiente térmico para escalar la temperatura", lopts,
                              format_func=core.MUSA_LAPSE.get, key="musa_lapse")
            mvalue = l2.number_input("K/m (positivo: enfría con la altura)", value=0.0065, step=0.0005,
                                     format="%.4f", key="musa_lapse_value",
                                     help="Se usa con «Constante», y con «Automático» si no hay niveles ni "
                                          "gradiente del producto.")
            rlds_param, rlds_method = None, "interpolation"
            if "rlds" in ds:
                rlds_method = st.radio(
                    "Onda larga del producto", list(core.MUSA_RLDS), format_func=core.MUSA_RLDS.get,
                    horizontal=True, key="musa_rlds",
                    help="«Sin corrección» interpola la onda larga del producto (predeterminado). "
                         "«Altura y cielo visible» es una corrección física opcional: puede dar valores muy "
                         "bajos en celdas altas y muy secas (limitación conocida, ver el manual); entonces "
                         "la escritura se detiene. «Solo cielo visible» corrige sin la altura.")
            if "rlds" not in ds:
                st.warning("El producto no trae onda larga incidente (MuSA la necesita).")
                if st.checkbox("Parametrizarla con la nubosidad diaria estimada desde la radiación solar "
                               "(adaptación de Crawford y Duchon 1999; ver el manual)", key="musa_cd"):
                    rlds_param = "crawford_duchon"
            if st.button("Escribir forzante MuSA", type="primary",
                         disabled=grid is None or ("rlds" not in ds and rlds_param is None)):
                try:
                    with st.spinner("Escalando y escribiendo…"):
                        res = core.export_musa(path, dem_file, res_m, mlapse, mvalue, rlds_param,
                                               freq="MS" if freq_label == "mes" else "D", rlds_method=rlds_method)
                    st.session_state.musa_export = (str(job_dir), res)
                except Exception as exc:
                    st.error(f"{type(exc).__name__}: {exc}")
            if st.session_state.get("musa_export") and st.session_state.musa_export[0] == str(job_dir):
                res = st.session_state.musa_export[1]
                st.success(f"Escritos {len(res['files'])} archivos en {res['forcing_dir']}")
                st.markdown("Valores para la configuración de MuSA (`config.py`):")
                st.code(f'nc_forcing_path = "{Path(res["forcing_dir"]).as_posix()}/"\n'
                        f'dem_path = "{Path(res["dem"]).as_posix()}"\n'
                        f'nc_maks_path = "{Path(res["mask"]).as_posix()}"\n'
                        f'date_ini = "{res["date_ini"]}"\n'
                        f'date_end = "{res["date_end"]}"\n'
                        f'dt = {res["dt"]}', language="python")
                st.caption(f"Máscara: {res['active_cells']:,} de {res['grid']['cells']:,} celdas con el centro "
                           "en la cuenca.")
                st.dataframe(pd.DataFrame(res["decisions"], columns=["variable", "método"]), hide_index=True,
                             use_container_width=True)
                with st.expander("Notas de la procedencia"):
                    for n in res["notes"]:
                        st.caption(n)
