"""Scientific figures with Matplotlib: PNG, SVG, PDF and animated GIF.

Draws a :class:`~forkairos.viz.scene.Scene`. Cells are drawn with ``pcolormesh`` on their
corners (the exact cells in the native CRS); the ``continuous`` view uses Gouraud shading
between the cell centres, a graphical interpolation only: the data are not changed, the
cells without data stay marked, and the footer says so. The layout is computed in
millimetres, so a figure of a given width always has the same type size.

:func:`save` writes the figure and, next to it, ``<name>.spec.json`` (the spec and its
record), so ``forkairos figure <name>.spec.json`` draws it again.
"""
from __future__ import annotations

import contextlib
import json
import math
import os
from pathlib import Path

import numpy as np

from forkairos.viz import i18n, scene as sc, styles
from forkairos.viz.spec import FigureSpec

MM = 1 / 25.4
OUTSIDE = "#ededeb"                  # outside the domain of the file (nothing downloaded there)
FORMATS = (".png", ".svg", ".pdf", ".gif")


@contextlib.contextmanager
def _rc(spec: FigureSpec, st: styles.Style):
    import matplotlib as mpl
    fam = [spec.font_family] if spec.font_family else list(st.font_family)
    size = spec.font_size or st.font_size
    rc = {"font.family": "sans-serif", "font.sans-serif": fam + list(mpl.rcParams["font.sans-serif"]),
          "font.size": size, "axes.titlesize": size, "axes.labelsize": size * 0.92,
          "xtick.labelsize": size * 0.85, "ytick.labelsize": size * 0.85, "legend.fontsize": size * 0.9,
          "text.color": st.ink, "axes.labelcolor": st.ink2, "xtick.color": st.ink2, "ytick.color": st.ink2,
          "axes.edgecolor": st.rule, "axes.linewidth": 0.6, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
          "xtick.major.size": 2.5, "ytick.major.size": 2.5, "hatch.linewidth": 0.5, "hatch.color": "#7a7a7a",
          "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "svg.hashsalt": "forkairos",
          "image.resample": False}
    import logging
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    with mpl.rc_context(rc):
        yield


def font_used(spec: FigureSpec, st: styles.Style) -> str:
    from matplotlib import font_manager
    fam = [spec.font_family] if spec.font_family else list(st.font_family)
    for f in fam:
        try:
            path = font_manager.findfont(font_manager.FontProperties(family=f), fallback_to_default=False)
            return font_manager.FontProperties(fname=path).get_name()
        except Exception:
            continue
    return font_manager.FontProperties(fname=font_manager.findfont("sans-serif")).get_name()


# ----------------------------------------------------------------------------- cartographic elements

def _nice(x: float) -> float:
    e = 10 ** math.floor(math.log10(x))
    for m in (1, 2, 5, 10):
        if m * e >= x:
            return m * e
    return 10 * e


def scalebar(ax, extent, metric: bool, lang: str, st: styles.Style, fs: float):
    x0, x1, y0, y1 = extent
    w = x1 - x0
    if not metric:
        return
    length = _nice(w * 0.2) if _nice(w * 0.2) <= w * 0.3 else _nice(w * 0.2) / 2
    bx, by = x0 + 0.05 * w, y0 + 0.06 * (y1 - y0)
    h = 0.012 * (y1 - y0)
    half = length / 2
    for i, c in enumerate(("#191919", "#ffffff")):
        ax.add_patch(_rect(bx + i * half, by, half, h, c, st.ink))
    km = length / 1000.0
    lab = f"{km:g} {i18n.text('km', lang)}"
    ax.text(bx + length / 2, by + 2.2 * h, lab, ha="center", va="bottom", fontsize=fs * 0.85, color=st.ink,
            path_effects=_halo())


def _rect(x, y, w, h, face, edge):
    from matplotlib.patches import Rectangle
    return Rectangle((x, y), w, h, facecolor=face, edgecolor=edge, linewidth=0.5, zorder=20)


def _halo(width: float = 2.2):
    from matplotlib import patheffects
    return [patheffects.withStroke(linewidth=width, foreground="white")]


def north_arrow(ax, extent, map_crs: str, st: styles.Style, fs: float):
    """An arrow to true north (it differs from grid north away from the central meridian)."""
    x0, x1, y0, y1 = extent
    cx, cy = x1 - 0.07 * (x1 - x0), y1 - 0.16 * (y1 - y0)
    to_ll = sc.transformer(map_crs, "EPSG:4326")
    to_map = sc.transformer("EPSG:4326", map_crs)
    lon, lat = to_ll.transform(cx, cy)
    nx_, ny_ = to_map.transform(lon, lat + 0.01)
    ang = math.atan2(nx_ - cx, ny_ - cy)
    L = 0.08 * (y1 - y0)
    dx, dy = L * math.sin(ang), L * math.cos(ang)
    ax.annotate("", xy=(cx + dx / 2, cy + dy / 2), xytext=(cx - dx / 2, cy - dy / 2),
                arrowprops={"arrowstyle": "-|>,head_width=0.25,head_length=0.5", "color": st.ink, "lw": 0.9},
                zorder=21)
    ax.text(cx + 0.62 * dx, cy + 0.62 * dy, i18n.text("north", "es"), ha="center", va="bottom",
            fontsize=fs * 0.9, color=st.ink, fontweight="semibold", path_effects=_halo(), zorder=21)


def _deg(v: float, axis: str, lang: str) -> str:
    hemi = ("S" if v < 0 else "N") if axis == "lat" else (("O" if lang == "es" else "W") if v < 0 else "E")
    s = f"{abs(v):.2f}".rstrip("0").rstrip(".")
    if lang == "es":
        s = s.replace(".", ",")
    return f"{s}°{hemi}"


def graticule(ax, extent, map_crs: str, lang: str, st: styles.Style):
    """Lines of longitude and latitude, labelled where they cross the left and bottom frame."""
    from matplotlib.ticker import MaxNLocator
    x0, x1, y0, y1 = extent
    to_ll = sc.transformer(map_crs, "EPSG:4326")
    to_map = sc.transformer("EPSG:4326", map_crs)
    xs = np.linspace(x0, x1, 60)
    ys = np.linspace(y0, y1, 60)
    bx, by = np.meshgrid(xs, ys)
    lon, lat = to_ll.transform(bx, by)
    lons = MaxNLocator(4, steps=[1, 2, 2.5, 5, 10]).tick_values(np.nanmin(lon), np.nanmax(lon))
    lats = MaxNLocator(4, steps=[1, 2, 2.5, 5, 10]).tick_values(np.nanmin(lat), np.nanmax(lat))
    xt, xl, yt, yl = [], [], [], []
    for lo in lons:
        la = np.linspace(np.nanmin(lat) - 0.2, np.nanmax(lat) + 0.2, 80)
        mx, my = to_map.transform(np.full_like(la, lo), la)
        ax.plot(mx, my, color="#000000", alpha=0.18, lw=0.4, zorder=9)
        k = np.argmin(np.abs(np.asarray(my) - y0))
        if x0 <= mx[k] <= x1:
            xt.append(mx[k]); xl.append(_deg(lo, "lon", lang))
    for la in lats:
        lo_ = np.linspace(np.nanmin(lon) - 0.2, np.nanmax(lon) + 0.2, 80)
        mx, my = to_map.transform(lo_, np.full_like(lo_, la))
        ax.plot(mx, my, color="#000000", alpha=0.18, lw=0.4, zorder=9)
        k = np.argmin(np.abs(np.asarray(mx) - x0))
        if y0 <= my[k] <= y1:
            yt.append(my[k]); yl.append(_deg(la, "lat", lang))
    ax.set_xticks(xt, xl)
    ax.set_yticks(yt, yl, rotation=90, va="center")
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)


def km_axes(ax, map_crs: str, lang: str):
    from pyproj import CRS
    utm = "UTM" in CRS.from_user_input(map_crs).name
    ax.xaxis.set_major_formatter(lambda v, p: f"{v / 1000:.0f}")
    ax.yaxis.set_major_formatter(lambda v, p: f"{v / 1000:.0f}")
    ax.set_xlabel(i18n.text("easting" if utm else "x_native", lang))
    ax.set_ylabel(i18n.text("northing" if utm else "y_native", lang))


# ----------------------------------------------------------------------------- panels

def _cell_lines(ax, grid: sc.Grid, color, lw, alpha=1.0, z=6):
    from matplotlib.collections import LineCollection
    segs = [np.c_[grid.X[i], grid.Y[i]] for i in range(grid.X.shape[0])]
    segs += [np.c_[grid.X[:, j], grid.Y[:, j]] for j in range(grid.X.shape[1])]
    ax.add_collection(LineCollection(segs, colors=color, linewidths=lw, alpha=alpha, zorder=z))


def _outside(g: sc.Grid, extent) -> bool:
    """Does the map frame reach beyond the file's grid?"""
    from matplotlib.path import Path as MPath
    x0, x1, y0, y1 = extent
    ring = np.r_[np.c_[g.X[0], g.Y[0]], np.c_[g.X[1:, -1], g.Y[1:, -1]],
                 np.c_[g.X[-1, ::-1], g.Y[-1, ::-1]], np.c_[g.X[-2::-1, 0], g.Y[-2::-1, 0]]]
    frame = np.c_[np.linspace(x0, x1, 20).tolist() + [x1] * 20 + np.linspace(x1, x0, 20).tolist() + [x0] * 20,
                  [y0] * 20 + np.linspace(y0, y1, 20).tolist() + [y1] * 20 + np.linspace(y1, y0, 20).tolist()]
    return not MPath(ring).contains_points(frame).all()


def _missing(ax, panel: sc.Panel, st: styles.Style):
    from matplotlib.collections import PolyCollection
    miss = panel.field.missing
    if not miss.any():
        return False
    g = panel.grid
    polys = []
    for i, j in zip(*np.nonzero(miss)):
        polys.append([(g.X[i, j], g.Y[i, j]), (g.X[i, j + 1], g.Y[i, j + 1]),
                      (g.X[i + 1, j + 1], g.Y[i + 1, j + 1]), (g.X[i + 1, j], g.Y[i + 1, j])])
    ax.add_collection(PolyCollection(polys, facecolor=styles.MISSING, edgecolor="#8a8a8a", hatch="////",
                                     linewidth=0.3, zorder=5))
    return True


def draw_panel(ax, scene: sc.Scene, panel: sc.Panel, st: styles.Style, fs: float):
    spec = scene.spec
    from pyproj import CRS
    metric = CRS.from_user_input(scene.map_crs).is_projected
    x0, x1, y0, y1 = panel.extent
    out = {"mesh": None, "missing": False, "contours": False, "cells": False, "outside": False}
    if panel.field is not None:
        # outside the downloaded domain: a neutral grey, not the light end of the palette
        ax.set_facecolor(OUTSIDE)
    else:
        ax.set_facecolor("none" if spec.transparent else st.background)
    r = panel.relief
    if r is not None:
        ext = r.extent
        if panel.field is None and spec.relief in ("hypsometric", "hypsometric_shaded"):
            from forkairos.viz import terrain
            es = scene.elevation_scale
            img = terrain.hypsometric_rgb(r, es.mpl_cmap(), es.vmin, es.vmax, shade=spec.relief == "hypsometric_shaded")
            ax.imshow(img, extent=ext, origin="upper", interpolation="bilinear", zorder=1)
        elif panel.field is None and spec.relief == "hillshade":
            from forkairos.viz import terrain
            ax.imshow(terrain.shade_rgba(r, 1.0), extent=ext, origin="upper", interpolation="bilinear", zorder=1)
    if panel.field is not None:
        cs = panel.color
        cmap, norm = cs.mpl_cmap(), cs.norm()
        g = panel.grid
        v = np.ma.masked_invalid(panel.values)
        if sc.representation(panel, spec) == "continuous":
            mesh = ax.pcolormesh(g.Xc, g.Yc, v, shading="gouraud", cmap=cmap, norm=norm, zorder=3,
                                 rasterized=True)
        else:
            mesh = ax.pcolormesh(g.X, g.Y, v, shading="flat", cmap=cmap, norm=norm, zorder=3,
                                 edgecolors="none", rasterized=True)
        out["mesh"] = mesh
        out["missing"] = _missing(ax, panel, st)
        if spec.cell_outline:
            _cell_lines(ax, g, "#ffffff", st.cell_line,
                        alpha=0.55 if sc.representation(panel, spec) == "cells" else 0.3)
            out["cells"] = True
        if r is not None and spec.relief == "hillshade":
            from forkairos.viz import terrain
            ax.imshow(terrain.shade_rgba(r, spec.relief_alpha), extent=r.extent, origin="upper",
                      interpolation="bilinear", zorder=4)
    if panel.overlay is not None:
        _cell_lines(ax, panel.overlay, st.ink, st.cell_line, alpha=0.6, z=7)
        out["cells"] = True
    if r is not None and spec.contour_interval and spec.relief != "none":
        x, y = r.centres()
        lv = r.contour_levels(spec.contour_interval)
        if len(lv):
            ax.contour(x, y, r.elevation, levels=lv, colors=st.ink, linewidths=0.35, alpha=0.55, zorder=8)
            out["contours"] = True
    for ring in panel.outline:
        ax.plot(ring[:, 0], ring[:, 1], color=st.ink, lw=st.line * 0.8, ls=(0, (4, 2.5)), zorder=10)
    for ring in panel.rings:
        ax.plot(ring[:, 0], ring[:, 1], color="white", lw=st.line + 1.4, zorder=10, solid_capstyle="round")
        ax.plot(ring[:, 0], ring[:, 1], color=st.ink, lw=st.line, zorder=11, solid_capstyle="round")
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    if spec.extent_mode == "individual" and not panel.spec.extent:
        # every panel fills its box: the extent grows to the box's shape (equal x and y scale)
        ax.set_aspect("equal", adjustable="datalim")
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            ax.apply_aspect()
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        panel.extent = (x0, x1, y0, y1)
    else:
        ax.set_aspect("equal", adjustable="box")
    if panel.field is not None:
        out["outside"] = _outside(panel.grid, (x0, x1, y0, y1))
    if spec.axes == "latlon":
        graticule(ax, panel.extent, scene.map_crs, spec.lang, st)
    elif spec.axes == "km":
        km_axes(ax, scene.map_crs, spec.lang)
    else:
        ax.set_xticks([]); ax.set_yticks([])
    if spec.scalebar:
        scalebar(ax, panel.extent, metric, spec.lang, st, fs)
    if spec.north_arrow and metric:
        north_arrow(ax, panel.extent, scene.map_crs, st, fs)
    for s in ax.spines.values():
        s.set_color(st.rule)
    head = " ".join(x for x in (panel.letter, panel.title if spec.panel_titles else "") if x)
    if head:
        ax.set_title(head, loc="left", fontsize=fs, fontweight=st.title_weight, color=st.ink, pad=3)
    if panel.notes:
        ax.text(0.99, 0.01, "\n".join(panel.notes), transform=ax.transAxes, ha="right", va="bottom",
                fontsize=fs * 0.75, color=st.ink2, path_effects=_halo(), zorder=22)
    return out


def _colorbar(fig, rect, cs: sc.ColorScale, mesh, lang: str, fs: float, st: styles.Style):
    import matplotlib as mpl
    cax = fig.add_axes(rect)
    if mesh is None:
        mesh = mpl.cm.ScalarMappable(norm=cs.norm(), cmap=cs.mpl_cmap())
    cb = fig.colorbar(mesh, cax=cax, orientation="horizontal", extend=cs.extend,
                      ticks=cs.levels if cs.levels and len(cs.levels) <= 12 else None)
    if cs.kind == "cyclic":
        cb.set_ticks([0, 90, 180, 270, 360], labels=["N", "E", "S", "O" if lang == "es" else "W", "N"])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=fs * 0.85, length=2, width=0.4)
    cb.set_label(cs.label, fontsize=fs * 0.92, color=st.ink, labelpad=2)
    if lang == "es":
        cb.ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(
            lambda v, p: (f"{v:g}").replace(".", ",").replace("-", "−")))
    return cb


# ----------------------------------------------------------------------------- figure

def figure(scene: sc.Scene, animated: bool = False):
    """The Matplotlib figure of ``scene`` (and what each panel drew)."""
    import matplotlib.pyplot as plt
    spec = scene.spec
    st = styles.style(spec.style)
    fs = spec.font_size or st.font_size
    n = len(scene.panels)
    ncols = spec.ncols or min(n, 3)
    nrows = math.ceil(n / ncols)
    W = spec.width_mm
    aspects = [(p.extent[3] - p.extent[2]) / (p.extent[1] - p.extent[0]) for p in scene.panels]
    left = 11.0 if spec.axes != "none" else 3.0
    if spec.axes == "km":
        left += 4.0
    right, gap_x = 3.0, (5.0 if spec.axes == "none" else 9.0)
    pw = (W - left - right - gap_x * (ncols - 1)) / ncols
    ph = spec.panel_height_mm or pw * float(np.median(aspects))
    line = fs * 0.3528 * 1.35                                  # one line of type, mm
    import textwrap
    tfs = spec.font_size or st.title_size
    chars = max(20, int((W - left) / (tfs * 0.3528 * 0.55)))
    title_text = "\n".join(textwrap.wrap(scene.title, chars)) if scene.title else ""
    title_lines = title_text.count("\n") + 1 if title_text else 0
    stamp_h = line * 1.3 if animated else 0.0
    title_h = title_lines * tfs * 0.3528 * 1.3 + stamp_h + 2.5
    ptitle = line * 1.2 if any(p.title or p.letter for p in scene.panels) else 0.0
    bottom_axis = 7.0 if spec.axes != "none" else 1.0
    gap_y = ptitle + bottom_axis + 2.0
    per_panel_cb = any(p.color is not None for p in scene.panels) and scene.shared is None
    cb_h = 0.0
    if scene.shared is not None or scene.elevation_scale is not None:
        cb_h = 3.0 + line * 2.6
    if per_panel_cb:
        gap_y += 3.0 + line * 2.6
    handles_n = sum((any(p.rings for p in scene.panels), any(p.outline for p in scene.panels),
                     spec.cell_outline or any(p.overlay is not None for p in scene.panels),
                     any(p.relief is not None for p in scene.panels) and bool(spec.contour_interval)
                     and spec.relief != "none",
                     any(p.field is not None for p in scene.panels),
                     any(p.field is not None and p.field.missing.any() for p in scene.panels)))
    legend_cols = max(1, min(handles_n, int(W / (fs * 6.5))))
    legend_h = line * 1.6 * math.ceil(handles_n / legend_cols) if spec.legend else 0.0
    fchars = max(30, int((W - left - 2) / (fs * 0.75 * 0.3528 * 0.5)))
    footer_lines = [x for f_ in scene.footer for x in textwrap.wrap(f_, fchars)]
    warn_lines = [x for w_ in scene.warnings for x in textwrap.wrap(i18n.text("warning", spec.lang) + " " + w_,
                                                                    int(fchars * 0.94))]
    footer_h = line * 0.95 * len(footer_lines) + line * len(warn_lines) + 1.5
    H = title_h + nrows * (ptitle + ph) + (nrows - 1) * (gap_y - ptitle) + bottom_axis + cb_h + legend_h \
        + footer_h + (3.0 + line * 2.6 if per_panel_cb else 0) + 2.0
    fig = plt.figure(figsize=(W * MM, H * MM), dpi=spec.dpi)
    fig.patch.set_facecolor("none" if spec.transparent else st.background)
    fig.patch.set_alpha(0.0 if spec.transparent else 1.0)
    drawn = []
    for k, panel in enumerate(scene.panels):
        r, c = divmod(k, ncols)
        x = left + c * (pw + gap_x)
        top = title_h + ptitle + r * (ph + gap_y)
        y = H - top - ph
        ax = fig.add_axes([x / W, y / H, pw / W, ph / H])
        out = draw_panel(ax, scene, panel, st, fs)
        drawn.append((ax, out))
        if per_panel_cb and panel.color is not None:
            yb = y - bottom_axis - 3.5
            _colorbar(fig, [(x + 0.1 * pw) / W, yb / H, 0.8 * pw / W, 2.4 / H], panel.color, out["mesh"],
                      spec.lang, fs, st)
    ycur = H - title_h - nrows * (ptitle + ph) - (nrows - 1) * (gap_y - ptitle) - bottom_axis
    if per_panel_cb:
        ycur -= 3.0 + line * 2.6
    if scene.shared is not None or scene.elevation_scale is not None:
        cs = scene.shared or scene.elevation_scale
        mesh = next((o["mesh"] for _, o in drawn if o["mesh"] is not None), None)
        cw = min(W * 0.55, 110.0)
        _colorbar(fig, [(W - cw) / 2 / W, (ycur - 4.6) / H, cw / W, 2.4 / H], cs, mesh, spec.lang, fs, st)
        ycur -= cb_h
    if spec.legend:
        handles = _legend_handles(scene, drawn, st)
        if handles:
            fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.5, (ycur - legend_h / 2) / H),
                       ncol=min(len(handles), legend_cols), frameon=False, fontsize=fs * 0.85, handlelength=1.6,
                       columnspacing=1.4, handletextpad=0.5)
        ycur -= legend_h
    if scene.title:
        fig.text(left / W, (H - 1.5) / H, title_text, ha="left", va="top", fontsize=tfs,
                 fontweight=st.title_weight, color=st.ink, linespacing=1.15)
    fig._fk_stamp_y = (H - title_h + stamp_h * 0.15 + 1.0) / H
    fig._fk_left = left / W
    yl = ycur - 0.5
    for w_ in warn_lines:
        fig.text(left / W, yl / H, w_, ha="left", va="top", fontsize=fs * 0.8, color="#8a3b00")
        yl -= line
    for f_ in footer_lines:
        fig.text(left / W, yl / H, f_, ha="left", va="top", fontsize=fs * 0.75, color=st.ink2)
        yl -= line * 0.95
    return fig, drawn


def _legend_handles(scene, drawn, st):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    lang = scene.spec.lang
    h = []
    if any(p.rings for p in scene.panels):
        h.append(Line2D([], [], color=st.ink, lw=st.line, label=i18n.text("basin", lang)))
    if any(p.outline for p in scene.panels):
        name = next((p.spec.outline_name for p in scene.panels if p.spec.outline_name), None)
        h.append(Line2D([], [], color=st.ink, lw=st.line * 0.8, ls=(0, (4, 2.5)),
                        label=name or i18n.text("domain", lang)))
    if any(o["cells"] for _, o in drawn):
        res = sorted({(p.source or p.overlay and None) and p.source.grid_label for p in scene.panels
                      if p.source is not None} | ({"grilla"} if any(p.overlay is not None for p in scene.panels)
                                                  and not any(p.source for p in scene.panels) else set()))
        label = sc.localise(i18n.text("cells", lang, res=", ".join(r for r in res if r)), lang) if res else "celdas"
        if any(p.overlay is not None for p in scene.panels) and not any(p.source for p in scene.panels):
            label = ("Celdas de la grilla meteorológica" if lang == "es" else "Meteorological grid cells")
        h.append(Line2D([], [], color=st.ink if not any(p.field is not None for p in scene.panels) else "#9a9a9a",
                        lw=0.6, label=label))
    if any(o["contours"] for _, o in drawn):
        h.append(Line2D([], [], color=st.ink, lw=0.4, alpha=0.6, label=i18n.text(
            "contours", lang, d=int(scene.spec.contour_interval))))
    if any(o["outside"] for _, o in drawn):
        h.append(Patch(facecolor=OUTSIDE, edgecolor=st.rule, lw=0.3, label=(
            "Fuera del dominio del archivo" if lang == "es" else "Outside the file's domain")))
    if any(o["missing"] for _, o in drawn):
        h.append(Patch(facecolor=styles.MISSING, edgecolor="#8a8a8a", hatch="////", lw=0.3,
                       label=i18n.text("missing", lang)))
    return h


def _metadata(scene: sc.Scene, fmt: str) -> dict:
    title = scene.title or " · ".join(p.title for p in scene.panels if p.title)
    desc = " | ".join(scene.footer)
    from forkairos import __version__
    if fmt == ".png":
        return {"Title": title, "Description": desc, "Software": f"forkairos {__version__} (matplotlib)",
                "Source": "; ".join(p.spec.source and Path(p.spec.source).name or "" for p in scene.panels)}
    if fmt == ".pdf":
        return {"Title": title, "Subject": desc, "Creator": f"forkairos {__version__}",
                "Keywords": "forkairos; meteorological forcing", "CreationDate": None, "ModDate": None}
    if fmt == ".svg":
        return {"Title": title, "Description": desc, "Creator": f"forkairos {__version__}", "Date": None,
                "Source": "; ".join(p.spec.source and Path(p.spec.source).name or "" for p in scene.panels)}
    return {}


def _relative_spec(spec: FigureSpec, folder: Path) -> dict:
    d = spec.to_dict()
    for p in d["panels"]:
        for a in ("source", "basin", "outline", "dem", "grid_overlay"):
            if p.get(a):
                try:
                    p[a] = Path(os.path.relpath(p[a], folder)).as_posix()
                except ValueError:                          # another drive: keep it
                    pass
    return d


def save(spec: FigureSpec, out: str | Path, write_spec: bool = True) -> dict:
    """Draw ``spec`` and write it to ``out`` (.png, .svg, .pdf or .gif); returns the record."""
    import matplotlib
    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt
    out = Path(out)
    fmt = out.suffix.lower()
    if fmt not in FORMATS:
        raise ValueError(f"format must be one of {FORMATS}")
    st = styles.style(spec.style)
    scene = sc.build(spec)
    try:
        with _rc(spec, st):
            if fmt == ".gif":
                rec = _save_gif(scene, out, st)
            else:
                fig, _ = figure(scene)
                out.parent.mkdir(parents=True, exist_ok=True)
                fig.savefig(out, dpi=spec.dpi, transparent=spec.transparent, metadata=_metadata(scene, fmt),
                            facecolor=fig.get_facecolor())
                plt.close(fig)
                rec = {}
        record = {**sc.record(scene), **rec, "font": font_used(spec, st), "output": out.name}
    finally:
        scene.close()
    spec.record = record
    if write_spec:
        d = _relative_spec(spec, out.parent.resolve())
        out.with_suffix(".spec.json").write_text(json.dumps(d, indent=1, ensure_ascii=False, default=str) + "\n",
                                                 encoding="utf-8")
    return record


# ----------------------------------------------------------------------------- animation

def _save_gif(scene: sc.Scene, out: Path, st: styles.Style) -> dict:
    """An animated GIF: every panel runs over the same period (synchronised), with a colour
    scale fixed over all frames of all panels."""
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    from forkairos.viz import stats
    spec = scene.spec
    seqs = []
    for p in scene.panels:
        if p.field is None:
            seqs.append(None)
            continue
        ps = p.spec
        start, end = ps.start, ps.end
        if not (start and end):
            raise ValueError("an animation needs start and end in each panel with a field")
        seqs.append(stats.frames(p.source, ps.variable, start, end, spec.every, spec.frame_stat, spec.max_frames))
    lengths = {len(s) for s in seqs if s is not None}
    if len(lengths) != 1:
        raise ValueError(f"the panels give different numbers of frames ({sorted(lengths)}): use the same period")
    nframes = lengths.pop()
    # a fixed colour scale over every frame of every panel
    vals = [f.values for s in seqs if s for f in s]
    for p, s in zip(scene.panels, seqs):
        if s:
            p.field = s[0]
    if scene.shared is not None:
        f0 = next(s for s in seqs if s)[0]
        cs = sc.color_scale(vals, f0.variable.canonical, f0.stat, f0.units, spec, sc.quantity_text(f0, spec.lang))
        scene.shared = cs
        for p in scene.panels:
            if p.field is not None:
                p.color = cs
    else:
        for p, s in zip(scene.panels, seqs):
            if s:
                p.color = sc.color_scale([f.values for f in s], s[0].variable.canonical, s[0].stat, s[0].units,
                                         spec, sc.quantity_text(s[0], spec.lang))
    for p in scene.panels:
        if p.field is not None:
            p.period_text = sc.period_text(p.field, p.source, spec.lang)
    fig, drawn = figure(scene, animated=True)
    stamp = fig.text(fig._fk_left, fig._fk_stamp_y, "", ha="left", va="bottom",
                     fontsize=(spec.font_size or st.font_size), color=st.ink2)

    def update(i):
        arts = []
        for (ax, o), p, s in zip(drawn, scene.panels, seqs):
            if s and o["mesh"] is not None:
                o["mesh"].set_array(np.ma.masked_invalid(s[i].values).ravel()
                                    if sc.representation(p, spec) == "cells" else np.ma.masked_invalid(s[i].values))
                arts.append(o["mesh"])
        f = next(s for s in seqs if s)[i]
        src = next(p.source for p, s in zip(scene.panels, seqs) if s)
        stamp.set_text(sc.period_text(f, src, spec.lang))
        return arts + [stamp]

    anim = FuncAnimation(fig, update, frames=nframes, blit=False)
    out.parent.mkdir(parents=True, exist_ok=True)
    anim.save(out, writer=PillowWriter(fps=spec.fps), dpi=spec.dpi,
              savefig_kwargs={"facecolor": fig.get_facecolor(), "transparent": spec.transparent})
    plt.close(fig)
    cs = scene.shared
    return {"frames": nframes, "fps": spec.fps, "every": spec.every,
            "fixed_color": None if cs is None else {"vmin": cs.vmin, "vmax": cs.vmax}}
