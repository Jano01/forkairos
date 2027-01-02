"""Interactive view of a scene with Plotly (the app).

Each panel is drawn in the **native CRS of its file**, where the product's cells are exact
rectangles: a heatmap whose bricks are the cell edges (WRF-SAAG: the 4 km Lambert x/y; a
lat/lon product: degrees, with the aspect corrected by cos(latitude)). Values, colour scale,
titles and notes come from the same :class:`~forkairos.viz.scene.Scene` as the exported
figure; only the geometry is re-read in the native CRS. The cursor shows the value, the cell
centre and the units. The ``continuous`` view is Plotly's smoothing between cell centres,
labelled as a graphical interpolation.
"""
from __future__ import annotations

import math

import numpy as np

from forkairos.viz import i18n, scene as sc, styles, terrain

OUTSIDE = "#ededeb"


def _native(panel: sc.Panel, map_crs: str):
    """Grid, basin rings, outline and extent of a panel in its file's CRS."""
    src = panel.source
    crs = src.crs if src is not None else map_crs
    g = sc.grid_of(src, crs) if src is not None else None
    rings = sc.basin_rings(panel.spec.basin, crs)[0] if panel.spec.basin else []
    outline = sc.basin_rings(panel.spec.outline, crs)[0] if panel.spec.outline else []
    x0, x1, y0, y1 = panel.extent
    xs = np.r_[np.linspace(x0, x1, 20), np.full(20, x1), np.linspace(x1, x0, 20), np.full(20, x0)]
    ys = np.r_[np.full(20, y0), np.linspace(y0, y1, 20), np.full(20, y1), np.linspace(y1, y0, 20)]
    ex, ey = sc.transformer(map_crs, crs).transform(xs, ys)
    return crs, g, rings, outline, (float(np.min(ex)), float(np.max(ex)), float(np.min(ey)), float(np.max(ey)))


def _sorted(g: sc.Grid, z: np.ndarray):
    xe, ye = g.native_x_edges, g.native_y_edges
    if xe[0] > xe[-1]:
        xe, z = xe[::-1], z[:, ::-1]
    if ye[0] > ye[-1]:
        ye, z = ye[::-1], z[::-1]
    return xe, ye, z


def _centres_lonlat(panel: sc.Panel, z_shape, flip_x: bool, flip_y: bool):
    src = panel.source
    if "lat" in src.ds.coords and src.ds["lat"].ndim == 2:
        lat, lon = src.ds["lat"].values, src.ds["lon"].values
    else:
        x, y = src.axes()
        lon, lat = np.meshgrid(x, y) if src.grid == "latlon" else sc.transformer(src.crs, "EPSG:4326").transform(
            *np.meshgrid(x, y))
    lat, lon = np.asarray(lat), np.asarray(lon)
    if flip_x:
        lat, lon = lat[:, ::-1], lon[:, ::-1]
    if flip_y:
        lat, lon = lat[::-1], lon[::-1]
    return np.dstack([lat, lon])


def figure(scene: sc.Scene, height: int = 620, frames: list | None = None, fps: float = 4.0):
    """The Plotly figure of ``scene``. ``frames``: per panel, a list of fields to animate
    (same length for every panel), drawn with the colour scale of the scene (fixed)."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    spec = scene.spec
    lang = spec.lang
    st = styles.style(spec.style)
    n = len(scene.panels)
    ncols = spec.ncols or min(n, 3)
    nrows = math.ceil(n / ncols)
    titles = [" ".join(x for x in (p.letter, p.title) if x) for p in scene.panels]
    fig = make_subplots(rows=nrows, cols=ncols, subplot_titles=titles, horizontal_spacing=0.06,
                        vertical_spacing=0.09 if nrows > 1 else 0.02)
    cb_done = False
    heat_index = []
    for k, panel in enumerate(scene.panels):
        r, c = divmod(k, ncols)
        row, col = r + 1, c + 1
        crs, g, rings, outline, ext = _native(panel, scene.map_crs)
        latlon = not __import__("pyproj").CRS.from_user_input(crs).is_projected
        scale = 1.0 if not latlon else 1.0 / 1000.0
        if panel.relief is not None or (panel.spec.dem and spec.relief != "none"):
            try:
                rel = terrain.load(panel.spec.dem, crs, (ext[0], ext[2], ext[1], ext[3]), max_pixels=600_000)
            except Exception:
                rel = None
            if rel is not None:
                x, y = rel.centres()
                kx = 1.0 if latlon else 1 / 1000.0
                if panel.field is None and spec.relief in ("hypsometric", "hypsometric_shaded", "hillshade"):
                    if spec.relief == "hillshade":
                        fig.add_trace(go.Heatmap(x=x * kx, y=y * kx, z=rel.shade, colorscale="gray", showscale=False,
                                                 hoverinfo="skip"), row=row, col=col)
                    else:
                        es = scene.elevation_scale
                        fig.add_trace(go.Heatmap(
                            x=x * kx, y=y * kx, z=rel.elevation, zmin=es.vmin, zmax=es.vmax,
                            colorscale=styles.plotly_scale(es.cmap), colorbar={"title": es.label, "len": 0.5},
                            hovertemplate=f"%{{z:.0f}} m<extra>{i18n.variable('elevation', lang)}</extra>"),
                            row=row, col=col)
                        if spec.relief == "hypsometric_shaded":
                            fig.add_trace(go.Heatmap(x=x * kx, y=y * kx, z=1 - rel.shade, zmin=0, zmax=1,
                                                     colorscale=[[0, "rgba(0,0,0,0)"], [1, "rgba(0,0,0,0.55)"]],
                                                     showscale=False, hoverinfo="skip"), row=row, col=col)
                panel._plotly_relief = (rel, x * kx, y * kx)
        if panel.field is not None:
            cs = panel.color
            xe, ye, z = _sorted(g, panel.values)
            fx, fy = g.native_x_edges[0] > g.native_x_edges[-1], g.native_y_edges[0] > g.native_y_edges[-1]
            k_ = 1 / 1000.0 if not latlon else 1.0
            units = panel.field.units
            cd = _centres_lonlat(panel, z.shape, fx, fy)
            missing = np.isnan(z)
            if missing.any():
                fig.add_trace(go.Heatmap(x=xe * k_, y=ye * k_, z=np.where(missing, 1.0, np.nan), showscale=False,
                                         colorscale=[[0, styles.MISSING], [1, styles.MISSING]],
                                         hovertemplate=i18n.text("missing", lang) + "<extra></extra>"),
                              row=row, col=col)
            smooth = "best" if sc.representation(panel, spec) == "continuous" else False
            show_cb = (not cb_done) if scene.shared is not None else True
            fig.add_trace(go.Heatmap(
                x=xe * k_, y=ye * k_, z=z, zmin=cs.vmin, zmax=cs.vmax, zsmooth=smooth,
                colorscale=styles.plotly_scale(cs.cmap), customdata=cd, showscale=show_cb,
                colorbar={"title": {"text": sc.localise(cs.label, lang), "side": "right"}, "len": 0.6,
                          "thickness": 12, **({"x": 1.0 + 0.02} if scene.shared is not None else
                                              {"x": (c + 1) / ncols - 0.01, "len": 0.8 / nrows,
                                               "y": 1 - (r + 0.5) / nrows})},
                hovertemplate=f"%{{z:.2f}} {units}<br>lat %{{customdata[0]:.3f}}, lon %{{customdata[1]:.3f}}"
                              f"<extra>{panel.name}</extra>"), row=row, col=col)
            heat_index.append(len(fig.data) - 1)
            cb_done = True
            if spec.cell_outline:
                lx, ly = [], []
                for v in xe * k_:
                    lx += [v, v, None]; ly += [ye[0] * k_, ye[-1] * k_, None]
                for v in ye * k_:
                    lx += [xe[0] * k_, xe[-1] * k_, None]; ly += [v, v, None]
                fig.add_trace(go.Scatter(x=lx, y=ly, mode="lines", line={"color": "rgba(255,255,255,0.45)",
                                                                          "width": 0.6},
                                         hoverinfo="skip", showlegend=False), row=row, col=col)
        else:
            heat_index.append(None)
        rel_data = getattr(panel, "_plotly_relief", None)
        if rel_data is not None and spec.contour_interval and spec.relief != "none":
            rel, x, y = rel_data
            lv = rel.contour_levels(spec.contour_interval)
            if len(lv):
                fig.add_trace(go.Contour(x=x, y=y, z=rel.elevation, contours={"coloring": "none", "start": lv[0],
                                                                               "end": lv[-1],
                                                                               "size": spec.contour_interval},
                                         line={"color": "rgba(25,25,25,0.45)", "width": 0.7}, showscale=False,
                                         hoverinfo="skip"), row=row, col=col)
        kk = 1 / 1000.0 if not latlon else 1.0
        for ring_set, dash, w in ((outline, "dash", 1.4), (rings, "solid", 2.4)):
            lx, ly = [], []
            for ring in ring_set:
                lx += list(ring[:, 0] * kk) + [None]
                ly += list(ring[:, 1] * kk) + [None]
            if lx:
                fig.add_trace(go.Scatter(x=lx, y=ly, mode="lines", hoverinfo="skip", showlegend=False,
                                         line={"color": st.ink, "width": w, "dash": dash}), row=row, col=col)
        xa = f"xaxis{'' if k == 0 else k + 1}"
        ya = f"yaxis{'' if k == 0 else k + 1}"
        ratio = 1.0 if not latlon else 1.0 / math.cos(math.radians((ext[2] + ext[3]) / 2))
        fig.layout[xa].update(range=[ext[0] * kk, ext[1] * kk], showgrid=False, zeroline=False,
                              title={"text": "lon [°]" if latlon else "x [km]", "font": {"size": 10}})
        fig.layout[ya].update(range=[ext[2] * kk, ext[3] * kk], showgrid=False, zeroline=False,
                              scaleanchor=xa.replace("axis", ""), scaleratio=ratio,
                              title={"text": "lat [°]" if latlon else "y [km]", "font": {"size": 10}})
    notes = scene.warnings + [n_ for p in scene.panels for n_ in p.notes]
    text = "<br>".join([f"<b>{i18n.text('warning', lang)}</b> {w}" for w in notes] + scene.footer)
    fig.add_annotation(text=text, xref="paper", yref="paper", x=0, y=-0.02, xanchor="left", yanchor="top",
                       showarrow=False, align="left", font={"size": 10, "color": st.ink2})
    fig.update_layout(height=height * nrows + 30 * len(notes + scene.footer), plot_bgcolor=OUTSIDE,
                      paper_bgcolor="white", title={"text": scene.title, "x": 0.01, "font": {"size": 15}},
                      margin={"l": 50, "r": 30, "t": 70, "b": 40 + 18 * len(notes + scene.footer)},
                      font={"family": "Segoe UI, Helvetica, Arial, sans-serif", "color": st.ink})
    if frames:
        _animate(fig, scene, frames, heat_index, fps)
    return fig


def _animate(fig, scene: sc.Scene, frames: list, heat_index: list, fps: float):
    import plotly.graph_objects as go
    n = {len(f) for f in frames if f}
    if len(n) != 1:
        raise ValueError("every animated panel needs the same number of frames")
    n = n.pop()
    src = next(p.source for p, f in zip(scene.panels, frames) if f)
    ref = next(f for f in frames if f)
    out = []
    for i in range(n):
        data, idx = [], []
        for p, f, h in zip(scene.panels, frames, heat_index):
            if f and h is not None:
                g = sc.grid_of(p.source, p.source.crs)
                _, _, z = _sorted(g, f[i].values)
                data.append(go.Heatmap(z=z))
                idx.append(h)
        out.append(go.Frame(data=data, traces=idx, name=str(i),
                            layout={"title": {"text": f"{scene.title}<br><sup>"
                                                      f"{sc.period_text(ref[i], src, scene.spec.lang)}</sup>"}}))
    fig.frames = out
    dur = int(1000 / max(fps, 0.1))
    labels = [sc.period_text(ref[i], src, scene.spec.lang) for i in range(n)]
    fig.update_layout(
        updatemenus=[{"type": "buttons", "x": 0, "y": 1.08, "xanchor": "left", "direction": "left", "buttons": [
            {"label": "▶", "method": "animate",
             "args": [None, {"frame": {"duration": dur, "redraw": True}, "fromcurrent": True, "transition": {"duration": 0}}]},
            {"label": "❚❚", "method": "animate",
             "args": [[None], {"frame": {"duration": 0, "redraw": False}, "mode": "immediate"}]}]}],
        sliders=[{"active": 0, "x": 0.08, "len": 0.9, "y": 1.08, "yanchor": "bottom", "currentvalue": {"visible": False},
                  "steps": [{"label": labels[i][-16:], "method": "animate",
                             "args": [[str(i)], {"frame": {"duration": 0, "redraw": True}, "mode": "immediate"}]}
                            for i in range(n)]}])
