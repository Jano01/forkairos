"""Scaling target: where the forcing is wanted, with the terrain it needs.

A target is a regular projected grid built from a DEM, or a set of points
(e.g. weather stations). Its static fields:

- ``elevation`` (m), always;
- ``slope``, ``aspect`` (radians; aspect clockwise from north, the direction the
  slope faces), ``horizon`` (radians, per azimuth) and ``svf`` (sky view
  factor, 0-1), for the grid; points get them only if given.

The grid is the DEM averaged to ``resolution``. Horizons are traced on that
same averaged DEM, over a margin ``horizon_buffer_m`` around the bounds, so
that ridges outside the target still cast shadows. At 200 m this misses
sub-cell relief; it is a stated approximation, not a hidden one.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import xarray as xr


@dataclass
class Target:
    ds: xr.Dataset
    crs: str | None
    kind: str          # "grid" or "points"

    @property
    def spatial_dims(self) -> tuple[str, ...]:
        return ("y", "x") if self.kind == "grid" else ("point",)

    @property
    def has_terrain(self) -> bool:
        return all(v in self.ds for v in ("slope", "aspect", "horizon", "svf"))

    @property
    def spacing_m(self) -> float | None:
        if self.kind != "grid":
            return None
        return float(abs(self.ds["x"].values[1] - self.ds["x"].values[0]))

    # ------------------------------------------------------------------ builders
    @classmethod
    def from_dem(cls, dem_path: str, bounds: tuple[float, float, float, float], resolution: float,
                 horizon_buffer_m: float = 5000.0, n_azimuth: int = 16) -> "Target":
        """Grid aligned to ``bounds`` (xmin, ymin, xmax, ymax, in the DEM's projected CRS)."""
        import rasterio
        from rasterio.warp import Resampling, reproject

        xmin, ymin, xmax, ymax = bounds
        nx = int(round((xmax - xmin) / resolution))
        ny = int(round((ymax - ymin) / resolution))
        if nx < 1 or ny < 1 or not np.isclose(nx * resolution, xmax - xmin) \
                or not np.isclose(ny * resolution, ymax - ymin):
            raise ValueError("bounds must be a whole number of cells of the given resolution")
        nb = int(np.ceil(horizon_buffer_m / resolution))

        with rasterio.open(dem_path) as src:
            if src.crs is None or src.crs.is_geographic:
                raise ValueError("The DEM must be in a projected (metric) CRS")
            crs = src.crs.to_string()
            dst = np.full((ny + 2 * nb, nx + 2 * nb), np.nan, dtype="float64")
            transform = rasterio.transform.from_origin(xmin - nb * resolution, ymax + nb * resolution,
                                                       resolution, resolution)
            reproject(rasterio.band(src, 1), dst, dst_transform=transform, dst_crs=src.crs,
                      dst_nodata=np.nan, resampling=Resampling.average)
            # GDAL's average smears the DEM edge one cell outwards: cells centred outside the
            # DEM are missing, not copies of its edge
            b = src.bounds
            cx = xmin - nb * resolution + (np.arange(dst.shape[1]) + 0.5) * resolution
            cy = ymax + nb * resolution - (np.arange(dst.shape[0]) + 0.5) * resolution
            dst[(cy < b.bottom) | (cy > b.top), :] = np.nan
            dst[:, (cx < b.left) | (cx > b.right)] = np.nan

        inner = dst[nb:nb + ny, nb:nb + nx]
        if np.isnan(inner).any():
            raise ValueError(f"The DEM does not cover the target bounds ({int(np.isnan(inner).sum())} empty cells)")
        margin = np.ones(dst.shape, dtype=bool)
        margin[nb:nb + ny, nb:nb + nx] = False
        margin_covered = float((~np.isnan(dst[margin])).mean()) if margin.any() else 1.0

        # centred differences; where a neighbour is missing (the DEM does not cover the whole
        # margin), one-sided differences inside the target instead
        dz_dy_rows, dz_dx = np.gradient(dst, resolution)
        if np.isnan(dst).any():
            gy_in, gx_in = np.gradient(inner, resolution) if min(ny, nx) > 1 else (np.zeros_like(inner),) * 2
            for g, g_in in ((dz_dy_rows, gy_in), (dz_dx, gx_in)):
                core = g[nb:nb + ny, nb:nb + nx]
                core[np.isnan(core)] = g_in[np.isnan(core)]
        dz_dy = -dz_dy_rows                     # rows go south; northward derivative
        slope = np.arctan(np.hypot(dz_dx, dz_dy))
        aspect = np.mod(np.arctan2(-dz_dx, -dz_dy), 2 * np.pi)
        azimuths = np.arange(n_azimuth) * 2 * np.pi / n_azimuth
        horizon = _horizons(dst, resolution, nb, ny, nx, azimuths)
        from forkairos.scaling.methods import sky_view_factor
        # of the tilted surface (Dozier and Frew 1990); was mean cos^2 h, a horizontal surface
        svf = sky_view_factor(horizon, slope[nb:nb + ny, nb:nb + nx], aspect[nb:nb + ny, nb:nb + nx], azimuths)

        x = xmin + (np.arange(nx) + 0.5) * resolution
        y = ymax - (np.arange(ny) + 0.5) * resolution
        sl = (slice(nb, nb + ny), slice(nb, nb + nx))
        ds = xr.Dataset(
            {
                "elevation": (("y", "x"), inner),
                "slope": (("y", "x"), slope[sl]),
                "aspect": (("y", "x"), aspect[sl]),
                "horizon": (("azimuth", "y", "x"), horizon),
                "svf": (("y", "x"), svf),
            },
            coords={"x": x, "y": y, "azimuth": azimuths},
        )
        ds = _add_latlon(ds, crs)
        ds.attrs = {"dem": str(dem_path), "resolution_m": resolution, "crs": crs,
                    "horizon_buffer_m": horizon_buffer_m, "n_azimuth": n_azimuth,
                    "horizon_margin_covered_fraction": round(margin_covered, 4)}
        return cls(ds, crs, "grid")

    @classmethod
    def from_points(cls, lat, lon, elevation, names=None) -> "Target":
        """Points without terrain: shortwave is then only interpolated (no slope or shading)."""
        lat, lon, elevation = (np.atleast_1d(np.asarray(a, dtype="float64")) for a in (lat, lon, elevation))
        names = names if names is not None else [f"p{i}" for i in range(lat.size)]
        ds = xr.Dataset({"elevation": ("point", elevation)},
                        coords={"point": list(names), "lat": ("point", lat), "lon": ("point", lon)})
        return cls(ds, "EPSG:4326", "points")


def _horizons(dem: np.ndarray, res: float, nb: int, ny: int, nx: int, azimuths: np.ndarray) -> np.ndarray:
    """Horizon elevation angle (radians, >= 0) of each inner cell, per azimuth."""
    from scipy.ndimage import map_coordinates

    filled = np.where(np.isnan(dem), -1e4, dem)      # outside the DEM: no obstruction
    rows, cols = np.mgrid[nb:nb + ny, nb:nb + nx].astype("float64")
    z0 = dem[nb:nb + ny, nb:nb + nx]
    out = np.zeros((azimuths.size, ny, nx))
    for k, az in enumerate(azimuths):
        best = np.zeros((ny, nx))
        for step in range(1, nb + 1):
            d = step * res
            r = rows - np.cos(az) * step             # north is up (lower row index)
            c = cols + np.sin(az) * step
            z = map_coordinates(filled, [r, c], order=1, mode="constant", cval=-1e4)
            best = np.maximum(best, np.arctan((z - z0) / d))
        out[k] = best
    return out


def _add_latlon(ds: xr.Dataset, crs: str) -> xr.Dataset:
    from pyproj import Transformer
    xx, yy = np.meshgrid(ds["x"].values, ds["y"].values)
    lon, lat = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform(xx, yy)
    ds = ds.assign_coords(lat=(("y", "x"), lat), lon=(("y", "x"), lon))
    ds["x"].attrs = {"standard_name": "projection_x_coordinate", "units": "m"}
    ds["y"].attrs = {"standard_name": "projection_y_coordinate", "units": "m"}
    return ds
