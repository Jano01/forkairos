"""What a figure shows, independent of the drawing library.

A :class:`Scene` holds, per panel, the field in display units, the **corners of the
product's cells** transformed to the map CRS, the basin rings, the relief, the extent and
the texts; and for the figure, the colour scale and the warnings. Both renderers
(:mod:`~forkairos.viz.render_mpl`, :mod:`~forkairos.viz.render_plotly`) draw this and
nothing else, so the app and the exported figure show the same cells, values and limits.

Cell geometry. The cell edges are the midpoints between the centres of the file's own axes
(half a step beyond the first and last): for WRF-SAAG the 4 km Lambert x/y axes, for a lat/lon
product its degrees. Each corner is transformed exactly to the map CRS; a cell is drawn as the
quadrilateral of its four corners. In the native CRS (``map_crs="native"``) the cells are the
file's exact rectangles. In another CRS the straight side between two corners differs from the
true (slightly curved) edge by much less than a metre at 4 km (tested).
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from forkairos.viz import i18n, stats, styles, terrain
from forkairos.viz.source import Source, open_source
from forkairos.viz.spec import FigureSpec, PanelSpec


def edges(c: np.ndarray) -> np.ndarray:
    """Cell edges of a 1D axis of centres (midpoints; half a step beyond the ends)."""
    c = np.asarray(c, "f8")
    if c.size == 1:
        return np.array([c[0] - 0.5, c[0] + 0.5])
    mid = (c[1:] + c[:-1]) / 2.0
    return np.r_[c[0] - (mid[0] - c[0]), mid, c[-1] + (c[-1] - mid[-1])]


def utm_crs(lon: float, lat: float) -> str:
    zone = int(math.floor((lon + 180.0) / 6.0)) + 1
    return f"EPSG:{32700 + zone if lat < 0 else 32600 + zone}"


def transformer(a: str, b: str):
    from pyproj import Transformer
    return Transformer.from_crs(a, b, always_xy=True)


def same_crs(a: str, b: str) -> bool:
    from pyproj import CRS
    return CRS.from_user_input(a) == CRS.from_user_input(b)


@dataclass
class Grid:
    """The cells of a source in the map CRS."""
    X: np.ndarray            # (ny+1, nx+1) corners
    Y: np.ndarray
    Xc: np.ndarray           # (ny, nx) centres
    Yc: np.ndarray
    native_x_edges: np.ndarray
    native_y_edges: np.ndarray
    native_crs: str
    exact: bool              # drawn in the native CRS: exact rectangles

    def bounds(self) -> tuple[float, float, float, float]:
        return (float(np.nanmin(self.X)), float(np.nanmax(self.X)), float(np.nanmin(self.Y)), float(np.nanmax(self.Y)))


def grid_of(src: Source, map_crs: str) -> Grid:
    x, y = src.axes()
    xe, ye = edges(x), edges(y)
    XX, YY = np.meshgrid(xe, ye)
    XC, YC = np.meshgrid(x, y)
    exact = same_crs(src.crs, map_crs)
    if not exact:
        tr = transformer(src.crs, map_crs)
        XX, YY = tr.transform(XX, YY)
        XC, YC = tr.transform(XC, YC)
    return Grid(np.asarray(XX), np.asarray(YY), np.asarray(XC), np.asarray(YC), xe, ye, src.crs, exact)


def basin_rings(path: str | Path, map_crs: str) -> tuple[list[np.ndarray], str]:
    import geopandas as gpd
    gdf = gpd.read_file(path)
    if gdf.crs is None:
        raise ValueError(f"{path}: the basin has no CRS")
    rings = []
    for geom in gdf.to_crs(map_crs).geometry:
        for poly in getattr(geom, "geoms", [geom]):
            if hasattr(poly, "exterior"):
                rings.append(np.asarray(poly.exterior.coords))
                rings += [np.asarray(r.coords) for r in poly.interiors]
    return rings, Path(path).stem


@dataclass
class ColorScale:
    cmap: str
    kind: str                      # sequential | diverging | cyclic
    vmin: float
    vmax: float
    levels: list[float] | None     # boundaries of discrete classes, or None (continuous)
    centre: float | None
    extend: str                    # neither | min | max | both
    label: str

    def norm(self):
        from matplotlib.colors import BoundaryNorm, Normalize, TwoSlopeNorm
        if self.levels is not None:
            return BoundaryNorm(self.levels, 256, extend=self.extend)
        if self.centre is not None and self.vmin < self.centre < self.vmax and \
                not math.isclose(self.centre - self.vmin, self.vmax - self.centre, rel_tol=1e-6):
            return TwoSlopeNorm(self.centre, self.vmin, self.vmax)
        return Normalize(self.vmin, self.vmax)

    def mpl_cmap(self):
        return styles.colormap(self.cmap)


@dataclass
class Panel:
    spec: PanelSpec
    source: Source | None
    field: stats.Field | None
    grid: Grid | None
    overlay: Grid | None            # cells outlined on a relief panel
    rings: list[np.ndarray]
    relief: terrain.Relief | None
    extent: tuple[float, float, float, float]   # xmin, xmax, ymin, ymax
    name: str
    period_text: str = ""
    title: str = ""
    letter: str = ""
    color: ColorScale | None = None
    notes: list[str] = field(default_factory=list)
    outline: list[np.ndarray] = field(default_factory=list)

    @property
    def values(self) -> np.ndarray | None:
        return None if self.field is None else self.field.values


@dataclass
class Scene:
    spec: FigureSpec
    panels: list[Panel]
    map_crs: str
    shared: ColorScale | None
    title: str
    footer: list[str]
    warnings: list[str]
    elevation_scale: ColorScale | None = None

    def close(self) -> None:
        for p in self.panels:
            if p.source is not None:
                p.source.close()


# ----------------------------------------------------------------------------- texts

def fmt_time(t: pd.Timestamp, daily: bool = False) -> str:
    return t.strftime("%Y-%m-%d") if daily else t.strftime("%Y-%m-%d %H:%M")


def period_text(f: stats.Field, src: Source, lang: str) -> str:
    tz = f" {src.time_zone}" if src.time_zone else ""
    if f.start is None:
        return ""
    if f.stat == "instant":
        if f.variable.interval and not src.daily_labels:
            return i18n.text("instant_interval", lang, a=fmt_time(f.start), b=fmt_time(f.end)) + tz
        return fmt_time(f.stamp, src.daily_labels) + ("" if src.daily_labels else tz)
    if src.daily_labels:
        return f"{fmt_time(f.start, True)} – {fmt_time(f.end - pd.Timedelta('1D'), True)}"
    return f"{fmt_time(f.start)} – {fmt_time(f.end)}{tz}"


def quantity_text(f: stats.Field, lang: str) -> str:
    label = i18n.variable(f.variable.canonical if f.variable.canonical in i18n.VARIABLES else f.variable.name, lang)
    s = i18n.stat(f.stat, lang)
    return f"{label} ({s})" if s else label


def short_product(product: str) -> str:
    """The product name without its long description in parentheses (kept when it is short)."""
    return product if len(product) <= 40 else (product.split("(")[0].strip() or product)


def localise(text: str, lang: str) -> str:
    """Decimal comma in Spanish (0,04°), leaving dates and DOIs alone."""
    if lang != "es":
        return text
    import re
    return re.sub(r"(?<![\d/.:-])(\d+)\.(\d+)(?=\s?(°|km|m\b))", r"\1,\2", text)


def representation(panel: "Panel", spec: FigureSpec) -> str:
    return panel.spec.representation or spec.representation


# ----------------------------------------------------------------------------- colour

def _nice_limits(lo: float, hi: float) -> tuple[float, float]:
    from matplotlib.ticker import MaxNLocator
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return 0.0, 1.0
    if hi <= lo:
        d = abs(lo) * 0.05 or 1.0
        return lo - d, hi + d
    t = MaxNLocator(6).tick_values(lo, hi)
    return float(t[0]), float(t[-1])


def color_scale(values: list[np.ndarray], canonical: str, stat: str, units: str, spec: FigureSpec,
                label: str) -> ColorScale:
    from matplotlib.ticker import MaxNLocator
    cmap, kind = styles.default_cmap(canonical, stat)
    if spec.cmap:
        cmap = spec.cmap
        kind = "diverging" if spec.centre is not None else ("cyclic" if spec.cmap in ("twilight", "twilight_shifted")
                                                           else "sequential")
    finite = [v[np.isfinite(v)] for v in values if v is not None]
    allv = np.concatenate(finite) if finite and sum(a.size for a in finite) else np.array([np.nan])
    lo, hi = float(np.nanmin(allv)), float(np.nanmax(allv))
    centre = spec.centre if spec.centre is not None else (styles.CENTRE.get(canonical) if kind == "diverging" else None)
    if kind == "cyclic":
        vmin, vmax = 0.0, 360.0
    elif spec.vmin is not None or spec.vmax is not None:
        vmin = spec.vmin if spec.vmin is not None else lo
        vmax = spec.vmax if spec.vmax is not None else hi
    else:
        vmin, vmax = _nice_limits(lo, hi)
        if kind == "diverging" and centre is not None:
            # symmetric about the centre, always: the neutral colour means the centre (0 °C), even
            # when every value is on one side; equal colour steps on both sides
            m = max(abs(centre - vmin), abs(vmax - centre))
            vmin, vmax = centre - m, centre + m
        if kind == "sequential" and stat == "sum" and lo >= 0:
            vmin = 0.0
    extend = {(False, False): "neither", (True, False): "min", (False, True): "max", (True, True): "both"}[
        (bool(lo < vmin - 1e-12), bool(hi > vmax + 1e-12))]
    levels = None
    if isinstance(spec.levels, int) and spec.levels > 1:
        levels = [float(v) for v in MaxNLocator(spec.levels).tick_values(vmin, vmax)]
        levels = [v for v in levels if vmin - 1e-9 <= v <= vmax + 1e-9] or [vmin, vmax]
        if len(levels) < 2:
            levels = [vmin, vmax]
    elif isinstance(spec.levels, (list, tuple)) and len(spec.levels) >= 2:
        levels = [float(v) for v in spec.levels]
        vmin, vmax = levels[0], levels[-1]
    return ColorScale(cmap, kind, float(vmin), float(vmax), levels, centre, extend,
                      spec.colorbar_label or f"{label} [{units}]")


# ----------------------------------------------------------------------------- extents

def _pad(b, pad_m):
    return (b[0] - pad_m, b[1] + pad_m, b[2] - pad_m, b[3] + pad_m)


def _ring_bounds(rings):
    xs = np.concatenate([r[:, 0] for r in rings])
    ys = np.concatenate([r[:, 1] for r in rings])
    return (float(xs.min()), float(xs.max()), float(ys.min()), float(ys.max()))


def extents(panels: list[Panel], spec: FigureSpec, metric: bool) -> None:
    pad = spec.pad_km * (1000.0 if metric else 1.0 / 111.0)
    base = []
    for p in panels:
        if p.spec.extent:
            base.append(tuple(p.spec.extent))
        elif p.rings or p.outline:
            base.append(_pad(_ring_bounds(p.rings + p.outline), pad))
        elif p.grid is not None:
            base.append(p.grid.bounds())
        elif p.relief is not None:
            base.append(p.relief.extent)
        else:
            raise ValueError("a panel needs a basin, a field or a DEM to place it")
    if spec.extent_mode == "union":
        u = (min(b[0] for b in base), max(b[1] for b in base), min(b[2] for b in base), max(b[3] for b in base))
        base = [u if not p.spec.extent else tuple(p.spec.extent) for p in panels]
    elif spec.extent_mode == "shared_scale":
        w = max(b[1] - b[0] for b in base)
        h = max(b[3] - b[2] for b in base)
        out = []
        for p, b in zip(panels, base):
            if p.spec.extent:
                out.append(b)
                continue
            cx, cy = (b[0] + b[1]) / 2, (b[2] + b[3]) / 2
            out.append((cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2))
        base = out
    for p, b in zip(panels, base):
        p.extent = tuple(float(v) for v in b)


def _inside(grid: Grid, extent) -> np.ndarray:
    x0, x1, y0, y1 = extent
    return (grid.Xc >= x0) & (grid.Xc <= x1) & (grid.Yc >= y0) & (grid.Yc <= y1)


# ----------------------------------------------------------------------------- compatibility

def compatibility(panels: list[Panel], lang: str) -> tuple[bool, list[str]]:
    """Can the fields share one colour scale? And the notes a comparison must carry."""
    fields_ = [p for p in panels if p.field is not None]
    notes = []
    if len(fields_) < 2:
        return True, notes
    key = lambda p: (p.field.variable.canonical, p.field.units)
    kinds = {key(p) for p in fields_}
    ok = len(kinds) == 1
    if not ok:
        why = "; ".join(f"{p.name}: {p.field.variable.name} [{p.field.units}]" for p in fields_)
        notes.append(i18n.text("incompatible", lang, why=why))
    natures = {(p.field.variable.nature, p.field.stat) for p in fields_}
    if ok and len({n for n, _ in natures}) > 1:
        notes.append(i18n.text("incompatible", lang, why="naturaleza temporal distinta" if lang == "es"
                               else "different time nature"))
    grids = {(p.source.grid_label, p.source.kind) for p in fields_}
    if len({g for g, _ in grids}) > 1:
        g = sorted({g for g, _ in grids})
        notes.append(i18n.text("different_grids", lang, a=g[0], b=g[1]))
    steps = {p.field.steps for p in fields_ if p.field.stat != "instant"}
    if ok and len(steps) > 1 and {p.field.stat for p in fields_} & {"sum"}:
        notes.append("acumulados sobre períodos de distinta duración" if lang == "es"
                     else "totals over periods of different length")
    return ok, notes


# ----------------------------------------------------------------------------- build

def _field(src: Source, p: PanelSpec) -> stats.Field:
    if p.variable not in src.variables:
        raise ValueError(f"{src.path.name}: no variable {p.variable!r}; available: {', '.join(src.variables)}")
    if p.stat:
        return stats.statistic(src, p.variable, p.stat, p.start, p.end)
    info = src.variables[p.variable]
    if info.nature == "static":
        return stats.instant(src, p.variable, None)
    if p.time is None and p.start is None:
        raise ValueError(f"panel {p.variable}: give time, or start, end and stat")
    if p.time is None:                       # an animation: its first frame
        info = src.variables[p.variable]
        i0, _ = stats.select(src, info, p.start, p.end)
        return stats.instant(src, p.variable, src.times[i0])
    return stats.instant(src, p.variable, p.time)


def resolve_map_crs(spec: FigureSpec, sources: list[Source | None], rings: list[list[np.ndarray]],
                    ring_crs_lonlat: list[tuple[float, float]]) -> str:
    if spec.map_crs == "native":
        crs = [s.crs for s in sources if s is not None]
        if not crs:
            return utm_crs(*ring_crs_lonlat[0]) if ring_crs_lonlat else "EPSG:4326"
        if any(not same_crs(c, crs[0]) for c in crs[1:]):
            raise ValueError("map_crs='native' needs every panel on the same native grid CRS; use 'utm'")
        return crs[0]
    if spec.map_crs == "utm":
        lon, lat = np.mean(np.array(ring_crs_lonlat), axis=0)
        return utm_crs(float(lon), float(lat))
    return spec.map_crs


def _centre_lonlat(p: PanelSpec, src: Source | None) -> tuple[float, float] | None:
    if p.basin:
        import geopandas as gpd
        c = gpd.read_file(p.basin).to_crs("EPSG:4326").union_all().centroid
        return (c.x, c.y)
    if src is not None:
        if "lat" in src.ds.coords and "lon" in src.ds.coords:
            return (float(src.ds["lon"].mean()), float(src.ds["lat"].mean()))
    if p.dem:
        import rasterio
        from rasterio.warp import transform_bounds
        with rasterio.open(p.dem) as f:
            b = transform_bounds(f.crs, "EPSG:4326", *f.bounds)
        return ((b[0] + b[2]) / 2, (b[1] + b[3]) / 2)
    return None


def build(spec: FigureSpec) -> Scene:
    """Read what ``spec`` asks for and compute the scene (fields, cells, extents, colours)."""
    spec.check()
    lang = spec.lang
    sources = [open_source(p.source) if p.source else None for p in spec.panels]
    overlays = [open_source(p.grid_overlay) if p.grid_overlay else None for p in spec.panels]
    centres = [c for p, s in zip(spec.panels, sources) if (c := _centre_lonlat(p, s)) is not None]
    if not centres:
        raise ValueError("cannot place the figure: give a basin, a DEM or a gridded source")
    map_crs = resolve_map_crs(spec, sources, [], centres)
    from pyproj import CRS
    metric = CRS.from_user_input(map_crs).is_projected
    warn: list[str] = []

    panels = []
    for k, (p, src, ov) in enumerate(zip(spec.panels, sources, overlays)):
        f = _field(src, p) if src is not None else None
        g = grid_of(src, map_crs) if src is not None else None
        og = grid_of(ov, map_crs) if ov is not None else None
        rings, bname = basin_rings(p.basin, map_crs) if p.basin else ([], "")
        name = p.name or bname or (short_product(src.product) if src is not None else "")
        panel = Panel(p, src, f, g, og, rings, None, (0, 1, 0, 1), name)
        if p.outline:
            panel.outline = basin_rings(p.outline, map_crs)[0]
        if ov is not None:
            ov.close()
        panels.append(panel)
    extents(panels, spec, metric)
    for panel in panels:
        p = panel.spec
        if p.dem and spec.relief != "none":
            x0, x1, y0, y1 = panel.extent
            panel.relief = terrain.load(p.dem, map_crs, (x0, y0, x1, y1))

    # colour scales: one shared when the fields are comparable, else one per panel
    with_field = [p for p in panels if p.field is not None]
    comparable, notes = compatibility(panels, lang)
    warn += notes
    shared = None
    if with_field:
        vis = [np.where(_inside(p.grid, p.extent), p.values, np.nan) for p in with_field]
        if spec.shared_colorbar and comparable:
            f0 = with_field[0].field
            shared = color_scale(vis, f0.variable.canonical, f0.stat, f0.units, spec, quantity_text(f0, lang))
            for p in with_field:
                p.color = shared
        else:
            for p, v in zip(with_field, vis):
                p.color = color_scale([v], p.field.variable.canonical, p.field.stat, p.field.units, spec,
                                      quantity_text(p.field, lang))
    elev = None
    reliefs = [p.relief for p in panels if p.relief is not None]
    if reliefs and spec.relief in ("hypsometric", "hypsometric_shaded") and not with_field:
        if spec.hypsometric_range:
            lo, hi = spec.hypsometric_range
        else:
            lo = min(float(np.nanmin(r.elevation)) for r in reliefs)
            hi = max(float(np.nanmax(r.elevation)) for r in reliefs)
            step = 250.0 if hi - lo <= 3000 else 500.0
            lo, hi = math.floor(lo / step) * step, math.ceil(hi / step) * step
        elev = ColorScale("fk_hyps", "sequential", lo, hi, None, None, "neither",
                          f"{i18n.variable('elevation', lang)} [m]")
    elif reliefs and spec.relief in ("hypsometric", "hypsometric_shaded"):
        warn.append("la tinta hipsométrica no se combina con un campo meteorológico (dos escalas de color); "
                    "se dibujan curvas de nivel" if lang == "es" else
                    "hypsometric tint is not combined with a meteorological field (two colour scales); "
                    "contours are drawn")

    # titles: what differs between panels goes to the panel, what is common to the figure
    for panel in panels:
        if panel.field is not None:
            panel.period_text = period_text(panel.field, panel.source, lang)
    desc = [(panel.name, panel.field and quantity_text(panel.field, lang), panel.period_text,
             panel.source and short_product(panel.source.product)) for panel in panels]
    varying = [len({d[i] for d in desc}) > 1 for i in range(4)]
    if all(panel.spec.name for panel in panels):
        varying[3] = False                     # named panels: the name says which product it is
    common = [desc[0][i] for i in range(4) if not varying[i] and desc[0][i]]
    for k, (panel, d) in enumerate(zip(panels, desc)):
        parts = [d[i] for i in range(4) if varying[i] and d[i]]
        panel.title = panel.spec.title or " · ".join(parts)
        panel.letter = f"({chr(97 + k)})" if spec.panel_letters and len(panels) > 1 else ""
        if panel.field is not None and panel.field.incomplete_cells:
            panel.notes.append(i18n.text("incomplete", lang, n=panel.field.incomplete_cells))
    title = spec.title if spec.title is not None else " · ".join(c for c in common[1:] + common[:1] if c)
    if len(panels) == 1 and spec.title is None:
        panel = panels[0]
        title = " · ".join(x for x in (desc[0][1], desc[0][0], desc[0][2]) if x) or panel.name
        panel.title = panel.spec.title or ""

    footer = []
    if spec.metadata:
        srcs = {}
        for panel in panels:
            if panel.source is not None:
                s = panel.source
                key = short_product(s.product)
                srcs.setdefault(key, (s.doi, s.grid_label, s.kind))
        for key, (doi, grid, kind) in srcs.items():
            what = {"chm": "forzante CHM" if lang == "es" else "CHM forcing",
                    "musa": "forzante MuSA" if lang == "es" else "MuSA forcing"}.get(kind, "")
            footer.append(f"{i18n.text('source', lang)}: {key}" + (f" (doi:{doi})" if doi else "")
                          + f" · {i18n.text('cells', lang, res=grid)}" + (f" · {what}" if what else ""))
        cont = [p for p in with_field if representation(p, spec) == "continuous"]
        if cont:
            res = "; ".join(sorted({p.source.grid_label for p in cont}))
            which = "" if len(cont) == len(panels) else ": " + ", ".join(p.letter or p.name for p in cont)
            footer.append(i18n.text("continuous", lang, res=res) + which)
        dems = {(r.product, round(r.resolution_m)) for r in reliefs}
        for prod, res in sorted(dems):
            footer.append(i18n.text("dem", lang, p=prod, r=res) + (
                f" · {i18n.text('contours', lang, d=int(spec.contour_interval))}"
                if spec.relief == "contours" or (with_field and spec.relief != "none" and spec.contour_interval)
                else ""))
        from forkairos import __version__
        footer.append(i18n.text("made_with", lang, v=__version__))
    for panel in panels:
        if panel.source is not None and panel.source.provenance_problems:
            warn.append(f"{panel.source.path.name}: " + "; ".join(panel.source.provenance_problems))
    footer = [localise(f, lang) for f in footer]
    warn = [localise(w, lang) for w in warn]
    return Scene(spec, panels, map_crs, shared, title, footer, warn, elev)


def record(scene: Scene) -> dict:
    """What the drawing used, for the spec written next to the figure."""
    import importlib.metadata as md
    from forkairos import __version__
    inputs = []
    for p in scene.panels:
        for role, path in (("source", p.spec.source), ("basin", p.spec.basin), ("outline", p.spec.outline),
                           ("dem", p.spec.dem),
                           ("grid_overlay", p.spec.grid_overlay)):
            if path:
                q = Path(path)
                entry = {"role": role, "file": q.name, "bytes": q.stat().st_size if q.exists() else None}
                if role == "source" and p.source is not None:
                    entry.update(write_id=p.source.write_id, product=p.source.product, kind=p.source.kind)
                inputs.append(entry)
    versions = {}
    for pkg in ("numpy", "xarray", "matplotlib", "pyproj", "rasterio", "plotly"):
        try:
            versions[pkg] = md.version(pkg)
        except md.PackageNotFoundError:
            pass
    return {
        "forkairos_version": __version__,
        "created": pd.Timestamp.now(tz="UTC").strftime("%Y-%m-%dT%H:%M:%SZ"),
        "map_crs": scene.map_crs,
        "inputs": inputs,
        "panels": [{"extent": list(p.extent), "period": p.period_text, "title": p.title,
                    "color": None if p.color is None else {"cmap": p.color.cmap, "vmin": p.color.vmin,
                                                           "vmax": p.color.vmax, "levels": p.color.levels,
                                                           "centre": p.color.centre}}
                   for p in scene.panels],
        "warnings": scene.warnings,
        "libraries": versions,
    }


def check_record(spec: FigureSpec) -> list[str]:
    """Differences between the inputs now and those recorded when the figure was drawn."""
    rec = spec.record or {}
    out = []
    recorded = [i for i in rec.get("inputs", []) if i.get("role") == "source"]
    now = [p.source for p in spec.panels if p.source]
    for r, path in zip(recorded, now):
        try:
            with open_source(path) as s:
                if r.get("write_id") and s.write_id != r["write_id"]:
                    out.append(f"{Path(path).name}: forkairos_write_id {s.write_id} differs from the recorded "
                               f"{r['write_id']} (the file was written again)")
        except Exception as exc:
            out.append(f"{Path(path).name}: {exc}")
    return out
