"""Relief from a DEM for display: elevation, hillshade and contours in the map CRS.

The hillshade is computed on the DEM's own metric grid (its UTM), so slopes are in metres
per metre; then elevation and shade are resampled to the map grid **for display only**.
A large DEM is read decimated (an average over blocks) to at most ``max_pixels``: the
figure says the resolution actually drawn. Nothing is written.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Relief:
    elevation: np.ndarray            # (ny, nx), north-up, m
    shade: np.ndarray                # (ny, nx), 0..1 (1 = lit)
    extent: tuple[float, float, float, float]   # xmin, xmax, ymin, ymax of the pixel edges, map CRS
    crs: str
    resolution_m: float              # spacing drawn (after decimation), on the DEM grid
    product: str
    vertical_datum: str
    path: Path

    def contour_levels(self, interval: float) -> np.ndarray:
        lo, hi = np.nanmin(self.elevation), np.nanmax(self.elevation)
        return np.arange(math.ceil(lo / interval) * interval, hi + 1e-9, interval)

    def centres(self) -> tuple[np.ndarray, np.ndarray]:
        ny, nx = self.elevation.shape
        x0, x1, y0, y1 = self.extent
        x = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx
        y = y1 - (np.arange(ny) + 0.5) * (y1 - y0) / ny
        return x, y


def hillshade(z: np.ndarray, dx: float, dy: float, azimuth: float = 315.0, altitude: float = 45.0,
              vert_exag: float = 1.0) -> np.ndarray:
    """Lambertian hillshade of a north-up grid (rows from north to south), 0..1."""
    from matplotlib.colors import LightSource
    filled = np.where(np.isfinite(z), z, np.nanmean(z))
    ls = LightSource(azdeg=azimuth, altdeg=altitude)
    return ls.hillshade(filled, vert_exag=vert_exag, dx=dx, dy=dy)


def load(path: str | Path, map_crs: str, bounds: tuple[float, float, float, float] | None = None,
         max_pixels: int = 2_000_000, azimuth: float = 315.0, altitude: float = 45.0,
         vert_exag: float = 1.0) -> Relief:
    """Read a DEM GeoTIFF (as :func:`forkairos.dem.fetch` writes it) for a map.

    ``bounds`` (xmin, ymin, xmax, ymax) in ``map_crs`` limits what is read; default the file.
    """
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.warp import reproject, transform_bounds
    from rasterio.windows import from_bounds

    path = Path(path)
    with rasterio.open(path) as f:
        tags = f.tags()
        src_crs = f.crs
        if not src_crs.is_projected:
            raise ValueError("the DEM must be on a metric grid (forkairos.dem writes the UTM of the domain)")
        window = None
        if bounds is not None:
            b = transform_bounds(map_crs, src_crs, *bounds, densify_pts=21)
            window = from_bounds(*b, transform=f.transform).round_offsets().round_lengths()
            window = window.intersection(rasterio.windows.Window(0, 0, f.width, f.height))
        w = window.width if window is not None else f.width
        h = window.height if window is not None else f.height
        k = max(1, math.ceil(math.sqrt(w * h / max_pixels)))
        out_shape = (max(1, int(h // k)), max(1, int(w // k)))
        z = f.read(1, window=window, out_shape=out_shape, resampling=Resampling.average if k > 1
                   else Resampling.nearest, masked=True).astype("f8").filled(np.nan)
        tr = f.window_transform(window) if window is not None else f.transform
        tr = tr * tr.scale(w / out_shape[1], h / out_shape[0])
    dx, dy = abs(tr.a), abs(tr.e)
    shade = hillshade(z, dx, dy, azimuth, altitude, vert_exag)
    shade = np.where(np.isfinite(z), shade, np.nan)

    same = rasterio.crs.CRS.from_user_input(map_crs) == src_crs
    if same:
        x0, y1 = tr.c, tr.f
        extent = (x0, x0 + dx * z.shape[1], y1 - dy * z.shape[0], y1)
        return Relief(z, shade, extent, map_crs, dx, tags.get("product", path.stem),
                      tags.get("vertical_datum", ""), path)
    # resample for display to a regular grid of the map CRS
    from rasterio.warp import calculate_default_transform
    left, bottom = tr.c, tr.f - dy * z.shape[0]
    right, top = tr.c + dx * z.shape[1], tr.f
    dst_tr, nx, ny = calculate_default_transform(src_crs, map_crs, z.shape[1], z.shape[0],
                                                 left, bottom, right, top)
    out = {}
    for name, arr in (("z", z), ("s", shade)):
        dst = np.full((ny, nx), np.nan)
        reproject(arr, dst, src_transform=tr, src_crs=src_crs, src_nodata=np.nan, dst_transform=dst_tr,
                  dst_crs=map_crs, dst_nodata=np.nan, resampling=Resampling.bilinear)
        out[name] = dst
    extent = (dst_tr.c, dst_tr.c + dst_tr.a * nx, dst_tr.f + dst_tr.e * ny, dst_tr.f)
    return Relief(out["z"], out["s"], extent, map_crs, dx, tags.get("product", path.stem),
                  tags.get("vertical_datum", ""), path)


def hypsometric_rgb(relief: Relief, cmap, vmin: float, vmax: float, shade: bool = True,
                    shade_strength: float = 0.55) -> np.ndarray:
    """RGBA image of the elevation tint, optionally multiplied by the hillshade."""
    z = (relief.elevation - vmin) / max(vmax - vmin, 1e-9)
    rgba = cmap(np.clip(z, 0, 1))
    if shade:
        s = np.nan_to_num(relief.shade, nan=1.0)
        k = 1.0 - shade_strength + shade_strength * s
        rgba[..., :3] = rgba[..., :3] * k[..., None]
    rgba[..., 3] = np.where(np.isfinite(relief.elevation), 1.0, 0.0)
    return rgba


def shade_rgba(relief: Relief, alpha: float = 0.5) -> np.ndarray:
    """Grey hillshade as an RGBA image (dark where shaded), for under or over a field."""
    s = np.nan_to_num(relief.shade, nan=1.0)
    rgba = np.zeros((*s.shape, 4))
    g = 0.15 + 0.85 * s
    rgba[..., 0] = rgba[..., 1] = rgba[..., 2] = g
    rgba[..., 3] = np.where(np.isfinite(relief.elevation), alpha, 0.0)
    return rgba
