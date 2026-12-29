"""Download a DEM for a domain, ready for :meth:`forkairos.scaling.Target.from_dem`.

Four global products, all public and without account (checked on 24-dic-2026). Each is
served as Cloud-Optimized GeoTIFF tiles of 1 x 1 degree, named by their south-west corner,
so only the blocks over the domain are read (not whole tiles):

========  ===========================  =====  =======  ============================  =========
key       product                      res.   surface  host                          datum
========  ===========================  =====  =======  ============================  =========
cop30     Copernicus DEM GLO-30        1"     DSM      AWS Open Data                 EGM2008
cop90     Copernicus DEM GLO-90        3"     DSM      AWS Open Data                 EGM2008
nasadem   NASADEM HGT v001             1"     DEM      Microsoft Planetary Computer  EGM96
alos      ALOS World 3D-30m (AW3D30)   1"     DSM      Microsoft Planetary Computer  EGM96
========  ===========================  =====  =======  ============================  =========

- DSM: surface including vegetation and buildings (Copernicus from TanDEM-X radar,
  2011-2015; AW3D30 from ALOS PRISM stereo, 2006-2011). NASADEM is SRTM (Feb-2000)
  reprocessed, with voids filled from ASTER GDEM and others, and covers 60 N - 56 S only.
- Planetary Computer blobs need a short-lived anonymous SAS token, requested from its
  public API on each run; it is never written to the provenance.
- A tile that does not exist at the provider (HTTP 404) is **not** assumed to be sea: an
  absent tile can be ocean, land the provider does not publish, or a gap of the catalogue,
  and the providers give no list of ocean tiles. It is an error naming the tiles, unless
  the caller states ``missing_tiles="sea"`` (then set to 0 m, as Copernicus advises for
  the ocean, and recorded).

The output is a GeoTIFF (float32, NaN as nodata) in a metric CRS (the domain's UTM zone
by default) at the product's nominal resolution or another one, with a margin around
the domain for the horizon computation of ``Target.from_dem``, and its provenance
record next to it (``<file>.tif.json``).
"""
from __future__ import annotations

import json
import logging
import math
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np

from forkairos.domain import Domain
from forkairos.provenance import Provenance

log = logging.getLogger(__name__)

PC_TOKEN_API = "https://planetarycomputer.microsoft.com/api/sas/v1/token/{collection}"


def _ns(v: int, width: int, upper: bool = True) -> str:
    s = ("N" if v >= 0 else "S") if upper else ("n" if v >= 0 else "s")
    return f"{s}{abs(v):0{width}d}"


def _ew(v: int, width: int, upper: bool = True) -> str:
    s = ("E" if v >= 0 else "W") if upper else ("e" if v >= 0 else "w")
    return f"{s}{abs(v):0{width}d}"


def _cop(arcsec: int) -> Callable[[int, int], str]:
    bucket = {1: "copernicus-dem-30m", 3: "copernicus-dem-90m"}[arcsec]
    def url(lat: int, lon: int) -> str:
        name = f"Copernicus_DSM_COG_{arcsec}0_{_ns(lat, 2)}_00_{_ew(lon, 3)}_00_DEM"
        return f"https://{bucket}.s3.amazonaws.com/{name}/{name}.tif"
    return url


def _nasadem(lat: int, lon: int) -> str:
    return ("https://nasademeuwest.blob.core.windows.net/nasadem-cog/v001/"
            f"NASADEM_HGT_{_ns(lat, 2, False)}{_ew(lon, 3, False)}.tif")


def _alos(lat: int, lon: int) -> str:
    return ("https://ai4edataeuwest.blob.core.windows.net/alos-dem/AW3D30_global/"
            f"ALPSMLC30_{_ns(lat, 3)}{_ew(lon, 3)}_DSM.tif")


@dataclass(frozen=True)
class DemProduct:
    key: str
    label: str
    arcsec: int                       # nominal spacing, arc-seconds
    resolution_m: float               # nominal spacing, metres (at the equator)
    surface: str                      # "DSM" (with vegetation and buildings) or "DEM"
    vertical_datum: str
    url: Callable[[int, int], str]    # (lat, lon) of the south-west corner -> tile URL
    citation: str
    doi: str
    license: str
    token_collection: str | None = None   # Planetary Computer collection, if a SAS token is needed


PRODUCTS: dict[str, DemProduct] = {
    "cop30": DemProduct(
        "cop30", "Copernicus DEM GLO-30", 1, 30.0, "DSM", "EGM2008", _cop(1),
        "European Space Agency (2022). Copernicus DEM, GLO-30. Produced using Copernicus "
        "WorldDEM-30 (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH 2014-2018, "
        "provided under COPERNICUS by the European Union and ESA.",
        "10.5270/ESA-c5d3d65", "Copernicus DEM licence: free, with attribution"),
    "cop90": DemProduct(
        "cop90", "Copernicus DEM GLO-90", 3, 90.0, "DSM", "EGM2008", _cop(3),
        "European Space Agency (2022). Copernicus DEM, GLO-90. Produced using Copernicus "
        "WorldDEM-90 (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH 2014-2018, "
        "provided under COPERNICUS by the European Union and ESA.",
        "10.5270/ESA-c5d3d65", "Copernicus DEM licence: free, with attribution"),
    "nasadem": DemProduct(
        "nasadem", "NASADEM HGT v001", 1, 30.0, "DEM", "EGM96", _nasadem,
        "NASA JPL (2020). NASADEM Merged DEM Global 1 arc second V001. NASA Land Processes DAAC.",
        "10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001", "NASA data: no restrictions, cite the DOI",
        token_collection="nasadem"),
    "alos": DemProduct(
        "alos", "ALOS World 3D-30m (AW3D30)", 1, 30.0, "DSM", "EGM96", _alos,
        "JAXA, ALOS World 3D-30m (AW3D30). Tadono, T. et al. (2014), Precise global DEM "
        "generation by ALOS PRISM, ISPRS Annals II-4, 71-76.",
        "10.5194/isprsannals-II-4-71-2014", "JAXA AW3D30 terms: free, with attribution (c)JAXA",
        token_collection="alos-dem"),
}


def tiles_for(bbox: tuple[float, float, float, float]) -> list[tuple[int, int]]:
    """South-west corners (lat, lon) of the 1-degree tiles that cover ``bbox`` (W, S, E, N)."""
    w, s, e, n = bbox
    lats = range(math.floor(s), max(math.ceil(n), math.floor(s) + 1))
    lons = range(math.floor(w), max(math.ceil(e), math.floor(w) + 1))
    return [(la, lo) for la in lats for lo in lons]


# ------------------------------------------------------------------ access
class _Tokens:
    """Anonymous Planetary Computer SAS tokens, one per collection, renewed before expiry."""

    def __init__(self, fetch_json: Callable[[str], dict] | None = None):
        self.fetch_json = fetch_json or (lambda url: json.load(urllib.request.urlopen(url, timeout=60)))
        self.cache: dict[str, tuple[str, float]] = {}

    def __call__(self, collection: str) -> str:
        tok, t = self.cache.get(collection, ("", 0.0))
        if not tok or time.time() - t > 30 * 60:
            tok = self.fetch_json(PC_TOKEN_API.format(collection=collection))["token"]
            self.cache[collection] = (tok, time.time())
        return tok


def _exists(url: str) -> bool:
    """False only for HTTP 404 (the tile is not provided: sea); other errors raise."""
    try:
        urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60).close()
        return True
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return False
        raise


def http_opener(tokens: _Tokens | None = None) -> Callable[[DemProduct, int, int], object]:
    """Open a tile over HTTP with GDAL's /vsicurl/ (reads only the needed COG blocks)."""
    tokens = tokens or _Tokens()

    def open_tile(product: DemProduct, lat: int, lon: int):
        import rasterio
        url = product.url(lat, lon)
        if product.token_collection:
            url = f"{url}?{tokens(product.token_collection)}"
        if not _exists(url):
            return None
        return rasterio.open(f"/vsicurl/{url}")
    return open_tile


# ------------------------------------------------------------------ fetch
@dataclass
class DemResult:
    path: Path
    crs: str
    resolution: float
    bounds: tuple[float, float, float, float]   # the domain, snapped to the grid (for Target.from_dem)
    extent: tuple[float, float, float, float]   # the whole file (domain + margin)
    provenance: Provenance
    missing_tiles: list[tuple[int, int]] = field(default_factory=list)
    empty_cells: int = 0                        # NaN cells left (voids) in the file

    def target(self, resolution: float | None = None, **kwargs):
        """``Target.from_dem`` on the domain, at the DEM resolution or a multiple of it."""
        from forkairos.scaling import Target
        res = resolution or self.resolution
        xmin, ymin, xmax, ymax = self.bounds
        snap = lambda v, f: f(v / res) * res
        b = (snap(xmin, math.floor), snap(ymin, math.floor), snap(xmax, math.ceil), snap(ymax, math.ceil))
        kwargs.setdefault("horizon_buffer_m", self.margin_m)
        return Target.from_dem(str(self.path), b, res, **kwargs)

    margin_m: float = 5000.0


def _grid(domain: Domain, crs: str, res: float, margin_m: float):
    from pyproj import Transformer
    w, s, e, n = domain.bbox
    tr = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    xmin, ymin, xmax, ymax = tr.transform_bounds(w, s, e, n, densify_pts=21)
    inner = (math.floor(xmin / res) * res, math.floor(ymin / res) * res,
             math.ceil(xmax / res) * res, math.ceil(ymax / res) * res)
    m = math.ceil(margin_m / res) * res
    outer = (inner[0] - m, inner[1] - m, inner[2] + m, inner[3] + m)
    return inner, outer


def fetch(domain: Domain, product: str = "cop30", out: str | Path | None = None,
          crs: str | None = None, resolution: float | None = None, margin_m: float = 5000.0,
          resampling: str | None = None,
          open_tile: Callable[[DemProduct, int, int], object] | None = None,
          missing_tiles: str = "error") -> DemResult:
    """Download ``product`` over ``domain`` (its buffered box) plus ``margin_m``, reprojected.

    Parameters
    ----------
    crs : metric CRS of the output; default the domain's UTM zone.
    resolution : output spacing in metres; default the product's nominal one (30 or 90).
    margin_m : extra border beyond the domain, so that the horizon of the edge cells can
        be computed (``Target.from_dem``'s ``horizon_buffer_m``).
    resampling : rasterio resampling name; default ``bilinear`` up to 1.5 times the
        nominal spacing and ``average`` for coarser outputs.
    open_tile : ``(product, lat, lon) -> rasterio dataset or None`` (None: the tile does
        not exist at the provider). Default: over HTTP.
    missing_tiles : ``"error"`` (default): a tile that does not exist stops the download,
        naming it; ``"sea"``: the caller confirms those tiles are ocean, set to 0 m.
    """
    import rasterio
    from pyproj import Transformer
    from rasterio.transform import from_origin
    from rasterio.warp import Resampling, reproject
    from rasterio.windows import from_bounds

    if product not in PRODUCTS:
        raise ValueError(f"Unknown DEM product {product!r}; choose one of {sorted(PRODUCTS)}")
    if missing_tiles not in ("error", "sea"):
        raise ValueError("missing_tiles must be 'error' or 'sea'")
    p = PRODUCTS[product]
    crs = crs or domain.gdf.estimate_utm_crs().to_string()
    if rasterio.crs.CRS.from_user_input(crs).is_geographic:
        raise ValueError("crs must be projected (metric): Target.from_dem needs metres")
    res = float(resolution or p.resolution_m)
    resampling = resampling or ("bilinear" if res <= 1.5 * p.resolution_m else "average")
    inner, outer = _grid(domain, crs, res, margin_m)
    nx = int(round((outer[2] - outer[0]) / res))
    ny = int(round((outer[3] - outer[1]) / res))
    transform = from_origin(outer[0], outer[3], res, res)

    # geographic box of the output, with one source pixel of margin for the interpolation
    to_geo = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    gw, gs, ge, gn = to_geo.transform_bounds(*outer, densify_pts=21)
    pad = 2 * p.arcsec / 3600.0
    gbox = (gw - pad, gs - pad, ge + pad, gn + pad)

    open_tile = open_tile or http_opener()
    dst = np.full((ny, nx), np.nan, dtype="float64")
    sea = np.zeros((ny, nx), dtype=bool)
    missing, used = [], []
    for lat, lon in tiles_for(gbox):
        src = open_tile(p, lat, lon)
        tmp = np.full((ny, nx), np.nan, dtype="float64")
        if src is None:
            missing.append((lat, lon))
            # mark the cells this absent tile covers as sea
            ones = np.ones((2, 2), dtype="float64")
            reproject(ones, tmp, src_transform=from_origin(lon, lat + 1, 0.5, 0.5), src_crs="EPSG:4326",
                      dst_transform=transform, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.nearest)
            sea |= ~np.isnan(tmp)
            continue
        with src:
            fw = from_bounds(*gbox, transform=src.transform)
            c0, r0 = max(0, math.floor(fw.col_off)), max(0, math.floor(fw.row_off))
            c1 = min(src.width, math.ceil(fw.col_off + fw.width))
            r1 = min(src.height, math.ceil(fw.row_off + fw.height))
            win = rasterio.windows.Window(c0, r0, c1 - c0, r1 - r0)
            data = src.read(1, window=win, masked=True).astype("float64").filled(np.nan)
            reproject(data, tmp, src_transform=src.window_transform(win), src_crs=src.crs,
                      src_nodata=np.nan, dst_transform=transform, dst_crs=crs, dst_nodata=np.nan,
                      resampling=getattr(Resampling, resampling))
        used.append((lat, lon))
        dst = np.where(np.isnan(dst), tmp, dst)
    if missing and missing_tiles == "error":
        raise ValueError(f"{len(missing)} {p.label} tile(s) do not exist at the provider: "
                         + ", ".join(p.url(la, lo) for la, lo in missing)
                         + ". An absent tile may be ocean, unpublished land or a catalogue gap; if these "
                           "are ocean, pass missing_tiles='sea' (set to 0 m); otherwise use another product")
    filled_sea = int((np.isnan(dst) & sea).sum())
    dst = np.where(np.isnan(dst) & sea, 0.0, dst)
    empty = int(np.isnan(dst).sum())

    out = Path(out or f"dem_{product}_{domain.name}_{int(res)}m.tif")
    out.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(out, "w", driver="GTiff", width=nx, height=ny, count=1, dtype="float32",
                       crs=crs, transform=transform, nodata=np.nan, compress="deflate",
                       predictor=3, tiled=True) as f:
        f.write(dst.astype("float32"), 1)
        f.update_tags(product=p.label, doi=p.doi, surface=p.surface, vertical_datum=p.vertical_datum,
                      units="m")

    prov = Provenance(product=f"dem:{product}")
    prov.add_input(request={"product": p.label, "tiles": [p.url(la, lo) for la, lo in used],
                            "missing_tiles": [p.url(la, lo) for la, lo in missing]})
    prov.config = {"crs": crs, "resolution_m": res, "resampling": resampling, "margin_m": margin_m,
                   "domain_bbox_wgs84": domain.bbox, "bounds": inner, "extent": outer}
    prov.notes += [f"{p.label} ({p.surface}, heights over {p.vertical_datum}); cite doi:{p.doi}. "
                   f"{p.citation} Licence: {p.license}."]
    if p.surface == "DSM":
        prov.notes.append("Surface model: includes vegetation and buildings (canopy height in forests).")
    if missing:
        prov.notes.append(f"{len(missing)} tile(s) absent at the provider, taken as sea because the caller "
                          f"said so (missing_tiles='sea'): {filled_sea} cells set to 0 m.")
    if empty:
        prov.notes.append(f"{empty} cells without data (voids) left as NaN.")
    prov.write(out)
    log.info("DEM %s: %s (%d x %d, %g m), %d tiles, %d missing, %d empty cells",
             product, out, nx, ny, res, len(used), len(missing), empty)
    return DemResult(out, crs, res, inner, outer, prov, missing, empty, margin_m=margin_m)
