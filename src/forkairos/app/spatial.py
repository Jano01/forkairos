"""The "Exploración espacial" tab of the app: maps, animation, comparison and export.

The widgets only fill a :class:`forkairos.viz.spec.FigureSpec`; what is drawn comes from
:mod:`forkairos.viz` (the same scene for the interactive view and the exported figure).
Read-only: no data file is written; figures go to ``<work>/figuras``.
"""
from __future__ import annotations

import datetime as dt
import json
from pathlib import Path

import pandas as pd

APP_MAX_FRAMES = 240          # the browser holds every frame: the app's own limit, configurable below
STAT_LABELS = {"instant": "Instante", "sum": "Acumulado", "mean": "Media", "min": "Mínimo", "max": "Máximo",
               "std": "Desviación estándar", "circmean": "Media circular"}
RELIEF_LABELS = {"none": "Sin relieve", "contours": "Curvas de nivel", "hillshade": "Sombreado",
                 "hypsometric": "Hipsometría", "hypsometric_shaded": "Hipsometría con sombreado"}
EXTENT_LABELS = {"individual": "Ajustada a cada cuenca", "shared_scale": "Escala cartográfica común",
                 "union": "Misma extensión"}


def basin_file(basin, work: Path) -> str | None:
    """The sidebar basin as a file, for the spec (the figure can then be drawn again)."""
    if basin is None:
        return None
    out = Path(work) / "figuras" / "cuenca_actual.gpkg"
    out.parent.mkdir(parents=True, exist_ok=True)
    basin.to_file(out, driver="GPKG")
    return str(out)


def describe(path: str) -> dict:
    """Variables, time span and grid of a file, for the widgets (lazy; nothing loaded)."""
    from forkairos.viz.source import open_source
    with open_source(path) as s:
        t = s.times
        return {"variables": {k: (v.canonical, v.nature, v.stats, v.units) for k, v in s.variables.items()},
                "start": None if t is None else t[0], "end": None if t is None else t[-1],
                "step": s.step, "grid": s.grid_label, "kind": s.kind, "product": s.product,
                "problems": s.provenance_problems}


def render(st, work: Path, basin, result_path: str | None, dem_path: str | None) -> None:
    from forkairos.viz import i18n, render_plotly, scene as sc, stats
    from forkairos.viz.spec import FigureSpec, PanelSpec
    work = Path(work)

    dem_in = st.text_input("DEM para el relieve (GeoTIFF, opcional)", value=dem_path or "", key="sx_dem",
                           help="Por defecto, el DEM de la descarga abierta. Cualquier GeoTIFF métrico sirve.")
    dem_path = dem_in if dem_in and Path(dem_in).exists() else None
    up = st.file_uploader("Abrir una figura guardada (.spec.json)", type=["json"], key="sx_spec_up")
    loaded = None
    if up is not None:
        try:
            loaded = FigureSpec.from_dict(json.loads(up.getvalue().decode("utf-8")))
            st.success("Configuración cargada: se dibuja tal como se guardó (las rutas deben existir aquí).")
        except Exception as exc:
            st.error(f"No pude leer la configuración: {exc}")

    if loaded is None:
        n = int(st.number_input("Paneles", 1, 6, 1, key="sx_n",
                                help="Varios paneles comparan productos, cuencas, instantes o el original "
                                     "frente al procesado."))
        bfile = basin_file(basin, work)
        panels = []
        cols = st.columns(n)
        for k, col in enumerate(cols):
            with col:
                st.markdown(f"**Panel ({chr(97 + k)})**")
                path = st.text_input("NetCDF de forkairos", value=result_path or "", key=f"sx_path{k}",
                                     help="Formato intermedio, forzante CHM, MuSA o CR2MET. Se abre sin "
                                          "cargarlo entero en memoria.")
                if not path or not Path(path).exists():
                    st.caption("Indica un archivo existente.")
                    continue
                try:
                    info = describe(path)
                except Exception as exc:
                    st.error(f"No pude abrirlo: {exc}")
                    continue
                st.caption(f"{info['product'][:60]} · celdas {info['grid']} · {info['kind']}")
                if info["problems"]:
                    st.warning("Procedencia: " + "; ".join(info["problems"]))
                names = list(info["variables"])
                var = st.selectbox("Variable", names, key=f"sx_var{k}",
                                   format_func=lambda v: f"{i18n.variable(info['variables'][v][0])} ({v})")
                canon, nature, allowed, units = info["variables"][var]
                if nature == "static" or info["start"] is None:
                    panels.append(PanelSpec(source=path, variable=var, basin=bfile, dem=dem_path))
                    continue
                stat = st.selectbox("Qué mostrar", ["instant", *allowed], key=f"sx_stat{k}",
                                    format_func=STAT_LABELS.get,
                                    help="Solo los estadísticos que admite la variable: acumulado para "
                                         "precipitación, media circular para la dirección del viento.")
                t0, t1 = info["start"].to_pydatetime(), info["end"].to_pydatetime()
                if stat == "instant":
                    d = st.date_input("Día", value=t0.date(), min_value=t0.date(), max_value=t1.date(),
                                      key=f"sx_day{k}")
                    h = st.slider("Hora (del archivo)", 0, 23, 12, key=f"sx_hour{k}")
                    panels.append(PanelSpec(source=path, variable=var, time=str(pd.Timestamp(d) + pd.Timedelta(hours=h)),
                                            basin=bfile, dem=dem_path))
                else:
                    a, b = st.date_input("Período [desde, hasta)", value=(t0.date(), min(t1.date(), t0.date()
                                                                                         + dt.timedelta(days=30))),
                                         min_value=t0.date(), max_value=t1.date(), key=f"sx_per{k}")
                    panels.append(PanelSpec(source=path, variable=var, start=str(a), end=str(b), stat=stat,
                                            basin=bfile, dem=dem_path))
        if not panels:
            st.info("Elige al menos un archivo para dibujar.")
            return

        with st.expander("Cartografía y color", expanded=False):
            c1, c2, c3 = st.columns(3)
            rep = c1.radio("Representación", ["cells", "continuous"], horizontal=True, key="sx_rep",
                           format_func={"cells": "Celdas originales",
                                        "continuous": "Interpolación gráfica"}.get,
                           help="La interpolación gráfica suaviza entre los centros de celda solo en pantalla: no "
                                "cambia los datos ni aumenta la resolución del producto.")
            relief = c2.selectbox("Relieve", list(RELIEF_LABELS), index=1, format_func=RELIEF_LABELS.get,
                                  key="sx_relief", disabled=dem_path is None,
                                  help="Necesita el DEM de la descarga." if dem_path is None else None)
            cint = c3.number_input("Curvas cada [m]", 100, 2000, 500, 100, key="sx_cint")
            extent = c1.selectbox("Extensión de los paneles", list(EXTENT_LABELS), format_func=EXTENT_LABELS.get,
                                  key="sx_extent")
            outline = c2.checkbox("Dibujar los bordes de las celdas", True, key="sx_outline")
            shared = c3.checkbox("Escala de color común", True, key="sx_shared",
                                 help="Solo si los campos son comparables (misma magnitud y unidades); si no, "
                                      "cada panel lleva la suya y la figura lo advierte.")
            cmap = c1.selectbox("Paleta", ["(según la variable)", "fk_blue", "fk_orange", "fk_teal", "fk_gray",
                                           "fk_temp", "fk_diff", "viridis", "cividis", "magma", "twilight"],
                                key="sx_cmap")
            vmin = c2.text_input("Mínimo de la escala", "", key="sx_vmin")
            vmax = c3.text_input("Máximo de la escala", "", key="sx_vmax")
            levels = c1.number_input("Niveles (0 = continua)", 0, 30, 0, key="sx_levels")
            lang = c2.radio("Idioma", ["es", "en"], horizontal=True, key="sx_lang")
        num = lambda s: float(s.replace(",", ".")) if s.strip() else None
        spec = FigureSpec(panels=panels, representation=rep, relief="none" if dem_path is None else relief,
                          contour_interval=float(cint), extent_mode=extent, cell_outline=outline,
                          shared_colorbar=shared, cmap=None if cmap.startswith("(") else cmap,
                          vmin=num(vmin), vmax=num(vmax), levels=int(levels) or None, lang=lang,
                          ncols=min(len(panels), 3))
    else:
        spec = loaded

    anim = st.toggle("Animación", key="sx_anim",
                     help="Recorre el tiempo con la escala de color fija para toda la secuencia.")
    frames = None
    try:
        scene = sc.build(spec)
    except Exception as exc:
        st.error(f"No se pudo construir la figura: {exc}")
        return
    try:
        if anim:
            with_time = [p for p in spec.panels if p.source]
            c1, c2, c3, c4 = st.columns(4)
            info = describe(with_time[0].source)
            t0 = info["start"].to_pydatetime()
            a = c1.date_input("Desde", value=t0.date(), key="sx_a0")
            b = c2.date_input("Hasta (excluido)", value=t0.date() + dt.timedelta(days=1), key="sx_a1")
            every = c3.selectbox("Paso", ["hora", "día"], key="sx_every")
            fps = c4.slider("Cuadros por segundo", 1, 12, 4, key="sx_fps")
            limit = int(st.number_input("Límite de cuadros en la app", 10, 2000, APP_MAX_FRAMES, 10, key="sx_lim",
                                        help="El navegador guarda todos los cuadros. Para animaciones más largas "
                                             "exporta un GIF (límite propio de Python y la CLI)."))
            spec.every = None if every == "hora" else "D"
            for p in spec.panels:
                if p.source:
                    p.start, p.end, p.stat, p.time = str(a), str(b), None, None
            frames = []
            for p in scene.panels:
                if p.source is None or p.field is None:
                    frames.append(None)
                    continue
                fr = stats.frames(p.source, p.spec.variable, str(a), str(b), spec.every, spec.frame_stat, limit)
                frames.append(fr)
            vals = [f.values for fr in frames if fr for f in fr]
            f0 = next(fr for fr in frames if fr)[0]
            cs = sc.color_scale(vals, f0.variable.canonical, f0.stat, f0.units, spec, sc.quantity_text(f0, spec.lang))
            for p, fr in zip(scene.panels, frames):
                if fr:
                    p.field, p.color = fr[0], cs
            scene.shared = cs if scene.shared is not None else None
        fig = render_plotly.figure(scene, frames=frames, fps=float(spec.fps if not anim else fps))
        st.plotly_chart(fig, use_container_width=True)
    except ValueError as exc:
        st.error(str(exc))
        return
    finally:
        scene.close()

    st.subheader("Exportar")
    c1, c2, c3, c4 = st.columns(4)
    fmt = c1.selectbox("Formato", [".png", ".pdf", ".svg", ".gif"], key="sx_fmt",
                       help="GIF: la animación del período elegido arriba.")
    width = c2.number_input("Ancho [mm]", 60.0, 400.0, 180.0, 5.0, key="sx_w")
    dpi = c3.number_input("Resolución [dpi]", 72, 1200, 300, 10, key="sx_dpi")
    style = c4.selectbox("Estilo", ["publication", "outreach"], key="sx_style",
                         format_func={"publication": "Publicación", "outreach": "Divulgación"}.get)
    c1, c2, c3, c4 = st.columns(4)
    title = c1.text_input("Título (vacío: automático)", key="sx_title")
    font = c2.text_input("Tipografía (vacío: la del estilo)", key="sx_font")
    fsize = c3.number_input("Tamaño de letra [pt] (0: la del estilo)", 0.0, 24.0, 0.0, 0.5, key="sx_fs")
    transparent = c4.checkbox("Fondo transparente", key="sx_tr")
    c1, c2, c3, c4 = st.columns(4)
    axes = c1.selectbox("Ejes", ["latlon", "km", "none"], key="sx_axes",
                        format_func={"latlon": "Latitud y longitud", "km": "Kilómetros UTM", "none": "Sin ejes"}.get)
    scalebar = c2.checkbox("Barra de escala", True, key="sx_sb")
    north = c3.checkbox("Norte", True, key="sx_n_arrow")
    meta = c4.checkbox("Fuente y período al pie", True, key="sx_meta")
    name = st.text_input("Nombre del archivo", "figura", key="sx_name")
    if st.button("Exportar la figura", type="primary"):
        from forkairos.viz import render_mpl
        spec.width_mm, spec.dpi, spec.style = float(width), int(dpi), style
        spec.title = title or None
        spec.font_family, spec.font_size = font or None, float(fsize) or None
        spec.transparent, spec.axes, spec.scalebar, spec.north_arrow, spec.metadata = \
            transparent, axes, scalebar, north, meta
        if fmt == ".gif" and not anim:
            st.error("Activa la animación para exportar un GIF.")
            return
        out = work / "figuras" / f"{core_slug(name)}{fmt}"
        try:
            with st.spinner("Dibujando..."):
                rec = render_mpl.save(spec, out)
        except Exception as exc:
            st.error(f"No se pudo exportar: {exc}")
            return
        st.success(f"Guardada en {out} (y su configuración en {out.with_suffix('.spec.json').name}).")
        for w in rec.get("warnings", []):
            st.warning(w)
        d1, d2 = st.columns(2)
        d1.download_button("Descargar la figura", out.read_bytes(), file_name=out.name)
        d2.download_button("Descargar su configuración (.spec.json)", out.with_suffix(".spec.json").read_bytes(),
                           file_name=out.with_suffix(".spec.json").name)


def core_slug(text: str) -> str:
    from forkairos.app import core
    return core._slug(text) or "figura"
