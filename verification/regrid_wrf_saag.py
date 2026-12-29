"""Case wrf_saag_regrid (verification/README.md): WRF-SAAG on the CR2MET grid and to CHM.

    python verification/regrid_wrf_saag.py OUT_DIR [DAY=2020-07-04] > wrf_saag_regrid.json

Network: data.gdex.ucar.edu (as wrf_saag_live). Volume: one day of El Yeso with the variables
CHM needs (tas, hurs, pr, uas, vas, rsds, rlds, ps): 26 cut files, ~430 MB of byte ranges
(estimate of the adapter). Nothing else is downloaded.

Checks:
1. the native intermediate (kept, unchanged by the regrid);
2. the regrid to the CR2MET grid: cells kept, stamps and coverage unchanged, validation,
   missing values, history of each variable;
3. precipitation: mass on the target cells against the mass of the source cells over the
   same area (planar, in the Lambert plane), and the spread of the true (geodesic) to planar
   area ratio of the target cells, which bounds what the planar weights leave out;
4. an independent check of the weights: the exact overlap recomputed for one target cell
   with a finer edge (64 points per side);
5. wind: the regridded components against the native ones at the nearest cell (a sanity
   bound, not a test of the interpolation), and the direction recomputed;
6. the CHM file: written from the regridded dataset, its variables and stamps, provenance.
"""
import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

from forkairos import Domain, io, provenance, regrid, schema
from forkairos.adapters import wrf_saag as W
from forkairos.writers import chm

OUT = Path(sys.argv[1])
DAY = sys.argv[2] if len(sys.argv) > 2 else "2020-07-04"
OUT.mkdir(parents=True, exist_ok=True)
dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")
want = ["tas", "hurs", "pr", "uas", "vas", "rsds", "rlds", "ps"]
f = W.fetch(dom, DAY, DAY, want, OUT / "cache", max_mb=600)
nat = f.ds
res = {"day": DAY, "download": f.provenance.config["download"],
       "native": {"sizes": dict(nat.sizes), "crs": nat.attrs.get("crs"), "variables": sorted(nat.data_vars)}}

grid = regrid.GRIDS["cr2met"]
out = regrid.regrid(nat, grid)
g = regrid.projected_geometry(nat, grid)
T = nat.sizes["time"]
src = nat.pr.transpose("time", "y", "x").values.reshape(T, -1)
mass_t = (out.pr.values.reshape(T, -1) * g["target_area_m2"]).sum(1)
mass_s = (src * g["overlap_m2"].sum(0)).sum(1)

from pyproj import Geod
geod = Geod(ellps="WGS84")
half = grid.spacing / 2
ratio = []
for la in out.lat.values:
    for lo in out.lon.values:
        lons, lats = regrid._cell_ring(lo, la, half, 64)
        a_geo = abs(geod.polygon_area_perimeter(lons, lats)[0])
        ratio.append(a_geo)
ratio = np.array(ratio) / g["target_area_m2"]

# independent recomputation of one row of weights with finer edges
from shapely.geometry import Polygon, box
k = len(g["target_area_m2"]) // 2
la, lo = out.lat.values[k // out.sizes["lon"]], out.lon.values[k % out.sizes["lon"]]
px, py = g["to_src"].transform(*regrid._cell_ring(lo, la, half, 64))
P = Polygon(zip(px, py))
X, Y = np.meshgrid(nat.x.values, nat.y.values)
fine = np.array([box(a - 2000, b - 2000, a + 2000, b + 2000).intersection(P).area for a, b in zip(X.ravel(), Y.ravel())])
fine /= fine.sum()

res["regrid"] = {
    "target": grid.label, "sizes": dict(out.sizes),
    "lat": out.lat.values.tolist(), "lon": out.lon.values.tolist(),
    "stamps_identical": bool((out.time.values == nat.time.values).all()),
    "coverage": [out.attrs.get(a) for a in schema.COVERAGE_ATTRS],
    "coverage_native": [nat.attrs.get(a) for a in schema.COVERAGE_ATTRS],
    "validation": [str(i) for i in schema.validate(out).issues],
    "nan": {v: int(out[v].isnull().sum()) for v in out.data_vars},
    "crs_attr_removed": "crs" not in out.attrs, "regridded_from_crs": out.attrs.get("regridded_from_crs"),
    "history": {v: out[v].attrs.get(schema.HISTORY_ATTR, "").split(" | ")[-1] for v in out.data_vars},
}
res["precipitation_mass"] = {
    "max_rel_diff_planar": float(np.max(np.abs(mass_t - mass_s) / np.maximum(mass_s, 1e-30))),
    "day_mass_target_kg": round(float(mass_t.sum() * 3600), 1), "day_mass_source_kg": round(float(mass_s.sum() * 3600), 1),
    "geodesic_to_planar_area_ratio": [round(float(ratio.min()), 6), round(float(ratio.max()), 6)],
    "ratio_spread_bounds_true_area_error": round(float((ratio.max() - ratio.min()) / ratio.mean()), 6),
    "weights_vs_64_point_edges_max_abs": float(np.abs(fine - g["weights"][k]).max()),
}
near = nat[["uas", "vas"]].isel(y=nat.sizes["y"] // 2, x=nat.sizes["x"] // 2)
res["wind"] = {"uas_mean_native_centre": round(float(near.uas.mean()), 2), "uas_mean_regridded": round(float(out.uas.mean()), 2),
               "vas_mean_native_centre": round(float(near.vas.mean()), 2), "vas_mean_regridded": round(float(out.vas.mean()), 2),
               "direction_recomputed": "sfcWindDir" in out and "recomputed" in out.sfcWindDir.attrs.get(schema.HISTORY_ATTR, "")}

prov = f.provenance
prov.notes.append(f"Resampled from {nat.sizes['y']} x {nat.sizes['x']} Lambert cells to {out.sizes['lat']} x "
                  f"{out.sizes['lon']} cells of the {grid.label} grid (precipitation conservative by exact overlap, "
                  "the rest bilinear in the source x/y): no detail added")
p_int = io.write_intermediate(out, OUT / "wrf_saag_cr2met.nc", prov)
p_chm = chm.write(out, OUT / "chm" / "forcing_chm.nc", prov, lapse_rate=0.0065)
c = xr.open_dataset(p_chm)
res["files"] = {"intermediate_provenance": provenance.check(p_int, full=True),
                "chm_provenance": provenance.check(p_chm, full=True),
                "chm_variables": sorted(c.data_vars), "chm_sizes": dict(c.sizes),
                "chm_first": str(c.time.values[0])[:16], "chm_last": str(c.time.values[-1])[:16],
                "native_still_valid": schema.validate(nat).errors == []}
print(json.dumps(res, indent=1, default=str))
