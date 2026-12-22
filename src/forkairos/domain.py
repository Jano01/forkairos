"""Spatial domain: the area for which forcings are requested."""
from __future__ import annotations

import math
from pathlib import Path

import geopandas as gpd
from shapely.geometry import box


class Domain:
    """Area of interest, from a vector file (any CRS) or from a bounding box.

    The download box is the area buffered by ``buffer_km`` (computed in a
    metric CRS), expressed in WGS84 and rounded **outwards**, so the requested
    area always contains the original one.

    Examples
    --------
    >>> Domain("basin.gpkg", buffer_km=10)                                  # doctest: +SKIP
    >>> Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")  # doctest: +SKIP
    """

    def __init__(self, path: str | Path | None = None, buffer_km: float = 10.0,
                 *, gdf: gpd.GeoDataFrame | None = None, name: str | None = None):
        if (path is None) == (gdf is None):
            raise ValueError("Give either a vector file path or a GeoDataFrame")
        if path is not None:
            self.path = Path(path)
            gdf = gpd.read_file(self.path)
            name = name or self.path.stem
        else:
            self.path = None
        if gdf.crs is None:
            raise ValueError("The domain geometry has no CRS")
        self.name = name or "domain"
        self.buffer_km = float(buffer_km)
        self.gdf = gdf[["geometry"]].copy()
        self.geometry = gdf.to_crs("EPSG:4326").union_all()

        metric = gdf.to_crs(gdf.estimate_utm_crs()) if gdf.crs.is_geographic else gdf
        buffered = metric.buffer(self.buffer_km * 1000.0).to_crs("EPSG:4326")
        w, s, e, n = (float(v) for v in buffered.total_bounds)
        q = 1e4  # round outwards to 1e-4 degrees
        self.west, self.south = math.floor(w * q) / q, math.floor(s * q) / q
        self.east, self.north = math.ceil(e * q) / q, math.ceil(n * q) / q

    @classmethod
    def from_bbox(cls, bbox: tuple[float, float, float, float], crs: str = "EPSG:4326",
                  buffer_km: float = 0.0, name: str = "bbox") -> "Domain":
        """Domain from ``(xmin, ymin, xmax, ymax)`` in ``crs``."""
        gdf = gpd.GeoDataFrame(geometry=[box(*bbox)], crs=crs)
        return cls(gdf=gdf, buffer_km=buffer_km, name=name)

    @property
    def bbox(self) -> tuple[float, float, float, float]:
        """(west, south, east, north) in WGS84 degrees, buffer included."""
        return (self.west, self.south, self.east, self.north)

    def __repr__(self) -> str:
        return (f"Domain(name={self.name!r}, buffer_km={self.buffer_km}, "
                f"bbox=({self.west}, {self.south}, {self.east}, {self.north}))")
