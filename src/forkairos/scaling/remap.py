"""Mass-conserving remapping of a regular lat/lon product grid to a projected target grid.

Bilinear interpolation does not conserve the integral of a flux: on the El Yeso
headwaters it loses 2.6 % of July 2020 precipitation (docs/EVALUACION_v2.md,
step 4). Two remedies, both built on the same matrix of overlap areas between
source cells and target cells (source cell edges densified and projected to
the target CRS, exact polygon intersections):

``conservative``
    First-order area-weighted average: each target cell gets the mean of the
    source cells it overlaps. Conserves the mass exactly; the field is
    piecewise constant (blocky at the source cell edges).

``bilinear_conserving``
    Each source cell s contributes to the target cells it overlaps, on the
    overlap pieces A[t, s]: the bilinear value times a factor (source value over
    the bilinear mean on s) or, where s has precipitation but its bilinear mean
    is zero, the constant source value (the ``conservative`` contribution of s
    only). The contributions of every source cell integrate exactly to its mass,
    so the mass over the covered target is conserved exactly at every time step.
    The target value is the area-weighted sum of the contributions it receives,
    so the mean of the final raster over a source cell is **not** in general the
    source value (target cells straddling a boundary mix contributions).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import xarray as xr
from scipy import sparse

METHODS = ("bilinear", "conservative", "bilinear_conserving")


@dataclass
class Overlap:
    """Overlap areas ``A[t, s]`` (m2) between target cells and source cells."""
    areas: sparse.csr_matrix
    target_area: np.ndarray        # (n_target,) m2
    shape_src: tuple[int, int]     # (n_lat, n_lon)
    shape_tgt: tuple[int, int]     # (n_y, n_x)

    @property
    def covered(self) -> np.ndarray:
        """Fraction of each target cell covered by source cells."""
        return np.asarray(self.areas.sum(axis=1)).ravel() / self.target_area


def overlap(src: xr.Dataset | xr.DataArray, target, densify: int = 16) -> Overlap:
    """Exact overlap areas between the source lat/lon cells and the target (y, x) cells."""
    import geopandas as gpd
    import shapely

    if target.kind != "grid":
        raise ValueError("Conservative remapping needs a target grid; points have no area")
    lat, lon = src["lat"].values, src["lon"].values
    if lat.size < 2 or lon.size < 2:
        raise ValueError("Conservative remapping needs at least 2 x 2 source cells")
    dlat, dlon = np.abs(np.diff(lat)), np.abs(np.diff(lon))
    if np.ptp(dlat) > 1e-6 or np.ptp(dlon) > 1e-6:
        raise ValueError("Conservative remapping needs a regular lat/lon source grid")
    dlat, dlon = float(dlat.mean()), float(dlon.mean())
    res = float(target.ds.attrs["resolution_m"])

    LON, LAT = np.meshgrid(lon, lat)                                   # (n_lat, n_lon), C order = s index
    boxes = shapely.box(LON - dlon / 2, LAT - dlat / 2, LON + dlon / 2, LAT + dlat / 2).ravel()
    boxes = shapely.segmentize(boxes, max(dlat, dlon) / densify)       # curved edges once projected
    src_cells = gpd.GeoSeries(boxes, crs="EPSG:4326").to_crs(target.crs).values

    X, Y = np.meshgrid(target.ds["x"].values, target.ds["y"].values)   # (n_y, n_x), C order = t index
    tgt_cells = shapely.box(X - res / 2, Y - res / 2, X + res / 2, Y + res / 2).ravel()

    tree = shapely.STRtree(src_cells)
    it, is_ = tree.query(tgt_cells, predicate="intersects")
    a = shapely.area(shapely.intersection(tgt_cells[it], src_cells[is_]))
    keep = a > 0
    A = sparse.csr_matrix((a[keep], (it[keep], is_[keep])), shape=(tgt_cells.size, src_cells.size))
    return Overlap(A, shapely.area(tgt_cells), (lat.size, lon.size), X.shape)


def _flat_src(da: xr.DataArray) -> np.ndarray:
    return da.transpose("time", "lat", "lon").values.reshape(da.sizes["time"], -1)


def conservative(da: xr.DataArray, ov: Overlap) -> np.ndarray:
    """Area-weighted mean over the covered part of each target cell; (time, n_y, n_x)."""
    rows = np.asarray(ov.areas.sum(axis=1)).ravel()
    if (rows <= 0).any():
        raise ValueError("Some target cells do not overlap any source cell")
    W = sparse.diags(1.0 / rows) @ ov.areas
    out = (W @ _flat_src(da).T).T
    return out.reshape((da.sizes["time"],) + ov.shape_tgt)


def bilinear_conserving(da: xr.DataArray, bilinear: xr.DataArray, ov: Overlap) -> tuple[np.ndarray, float]:
    """Bilinear field rescaled per source cell, contribution by contribution (see the module
    docstring). Returns the values and the fraction of target values (over time) that
    receive a constant (``conservative``) contribution from a source cell whose bilinear
    mean is zero."""
    nt = da.sizes["time"]
    s = _flat_src(da)                                                  # (time, ns)
    b = bilinear.transpose("time", "y", "x").values.reshape(nt, -1)    # (time, nt_cells)
    col = np.asarray(ov.areas.sum(axis=0)).ravel()                     # area of s inside the target
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_b = (ov.areas.T @ b.T).T / col                            # bilinear mean over each s
        factor = np.where(mean_b > 0, s / mean_b, 0.0)
        const = np.where(mean_b > 0, 0.0, s)                           # zero bilinear mean: constant value
    factor[:, col <= 0] = 0.0                                          # cells outside the target: unused
    const[:, col <= 0] = 0.0
    rows = np.asarray(ov.areas.sum(axis=1)).ravel()
    with np.errstate(divide="ignore"):
        inv = np.where(rows > 0, 1.0 / rows, np.nan)                   # uncovered target cells: NaN
    W = sparse.diags(np.nan_to_num(inv)) @ ov.areas
    out = b * (W @ factor.T).T + (W @ const.T).T
    out[:, rows <= 0] = np.nan
    touched = (ov.areas.astype(bool).astype(float) @ (const > 0).T.astype(float)).T > 0
    return out.reshape((nt,) + ov.shape_tgt), float(touched.mean())


def mass(values: np.ndarray, ov: Overlap) -> np.ndarray:
    """Area integral of a (time, n_y, n_x) field over the part of the target the source
    covers, per time step (the same area :func:`source_mass` integrates over)."""
    covered = np.asarray(ov.areas.sum(axis=1)).ravel()
    return values.reshape(values.shape[0], -1) @ covered


def source_mass(da: xr.DataArray, ov: Overlap) -> np.ndarray:
    """Integral of the source field over the part of the target each source cell covers."""
    col = np.asarray(ov.areas.sum(axis=0)).ravel()
    return _flat_src(da) @ col
