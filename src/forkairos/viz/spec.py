"""A figure as JSON: everything needed to draw it again.

:class:`FigureSpec` holds what the user chose (files, variables, instants or periods,
cartography, colours, typography, language, export). When a figure is drawn, the spec is
written next to it (``<figure>.spec.json``) with a ``record``: forkairos version, the
``forkairos_write_id`` and size of each input file, the colour limits and map extents
actually used, the font found and the library versions. Reading that file and drawing it
again (``forkairos figure <spec>``) gives the same figure; if an input changed (another
write), the drawing warns.

Relative paths are relative to the folder of the spec file.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

SPEC_VERSION = 1
MAP_CRS = ("utm", "native")                     # or any CRS string (EPSG:32719...)
EXTENT_MODES = ("individual", "shared_scale", "union")
RELIEF = ("none", "contours", "hillshade", "hypsometric", "hypsometric_shaded")
REPRESENTATION = ("cells", "continuous")
AXES = ("latlon", "km", "none")


@dataclass
class PanelSpec:
    source: str | None = None        # forkairos NetCDF; None: a relief-only panel
    variable: str | None = None      # name in the file (t for CHM, tas for the intermediate format)
    time: str | None = None          # an instant (the nearest stamp)
    start: str | None = None         # or a period [start, end) and a statistic
    end: str | None = None
    stat: str | None = None
    basin: str | None = None         # vector file of the basin outline
    outline: str | None = None       # a second outline, dashed (the download domain, a CHM mesh...)
    outline_name: str | None = None  # its legend label
    dem: str | None = None           # DEM GeoTIFF for the relief
    name: str | None = None          # a name for the panel (basin, product...)
    title: str | None = None         # overrides the automatic title
    extent: list[float] | None = None   # [xmin, xmax, ymin, ymax] in the map CRS, overrides the mode
    grid_overlay: str | None = None  # a forkairos NetCDF whose cells are outlined (on a relief panel)
    representation: str | None = None   # cells | continuous for this panel (default: the figure's)


@dataclass
class FigureSpec:
    panels: list[PanelSpec] = field(default_factory=list)
    # cartography
    map_crs: str = "utm"
    extent_mode: str = "individual"
    pad_km: float = 3.0
    axes: str = "latlon"
    scalebar: bool = True
    north_arrow: bool = True
    # what is drawn
    representation: str = "cells"
    cell_outline: bool = True
    relief: str = "contours"
    relief_alpha: float = 0.35
    contour_interval: float | None = 500.0
    hypsometric_range: list[float] | None = None
    # colour
    cmap: str | None = None
    vmin: float | None = None
    vmax: float | None = None
    levels: int | list[float] | None = None
    centre: float | None = None
    shared_colorbar: bool = True
    colorbar_label: str | None = None
    # layout and type
    ncols: int | None = None
    width_mm: float = 180.0
    panel_height_mm: float | None = None
    dpi: int = 300
    style: str = "publication"
    font_family: str | None = None
    font_size: float | None = None
    lang: str = "es"
    title: str | None = None
    panel_titles: bool = True
    panel_letters: bool = True
    legend: bool = True
    metadata: bool = True
    transparent: bool = False
    # animation
    fps: float = 4.0
    every: str | None = None          # None: each stamp; "D": one frame per day (with stat)
    frame_stat: str = "mean"
    max_frames: int = 2000            # Python and CLI; the app uses its own, lower limit
    # written when drawn
    record: dict = field(default_factory=dict)
    version: int = SPEC_VERSION

    def check(self) -> None:
        for name, allowed in (("extent_mode", EXTENT_MODES), ("relief", RELIEF),
                              ("representation", REPRESENTATION), ("axes", AXES)):
            if getattr(self, name) not in allowed:
                raise ValueError(f"{name} must be one of {allowed}")
        if self.lang not in ("es", "en"):
            raise ValueError("lang must be 'es' or 'en'")
        if not self.panels:
            raise ValueError("a figure needs at least one panel")
        for p in self.panels:
            if p.source and not p.variable:
                raise ValueError(f"panel {p.source}: give the variable")
            if p.representation not in (None, *REPRESENTATION):
                raise ValueError(f"representation must be one of {REPRESENTATION}")
            if p.stat and not (p.start and p.end):
                raise ValueError("a statistic needs start and end")

    # -- JSON
    def to_dict(self) -> dict:
        return asdict(self)

    def to_json(self, path: str | Path | None = None) -> str:
        text = json.dumps(self.to_dict(), indent=1, ensure_ascii=False, default=str)
        if path is not None:
            Path(path).write_text(text + "\n", encoding="utf-8")
        return text

    @classmethod
    def from_dict(cls, d: dict) -> "FigureSpec":
        d = dict(d)
        known = {f.name for f in fields(cls)}
        unknown = set(d) - known
        if unknown:
            raise ValueError(f"unknown figure settings: {sorted(unknown)}")
        pk = {f.name for f in fields(PanelSpec)}
        panels = []
        for p in d.pop("panels", []):
            bad = set(p) - pk
            if bad:
                raise ValueError(f"unknown panel settings: {sorted(bad)}")
            panels.append(PanelSpec(**p))
        return cls(panels=panels, **d)

    @classmethod
    def from_json(cls, path: str | Path) -> "FigureSpec":
        path = Path(path)
        spec = cls.from_dict(json.loads(path.read_text(encoding="utf-8")))
        spec.resolve_paths(path.parent)
        return spec

    def resolve_paths(self, base: str | Path) -> None:
        """Make relative input paths relative to ``base`` (the folder of the spec file)."""
        base = Path(base)
        for p in self.panels:
            for a in ("source", "basin", "outline", "dem", "grid_overlay"):
                v = getattr(p, a)
                if v and not Path(v).is_absolute():
                    setattr(p, a, str((base / v).resolve()))
