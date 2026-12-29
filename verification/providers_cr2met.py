"""Case cr2met_live (verification/README.md): CR2MET from the CR2 server, El Yeso box.

    python verification/providers_cr2met.py OUT_DIR > cr2met_live.json

Network: ftp.cr2.cl, public. Volume (29-dic-2026): the listings (a few kB each) and seven
monthly national files of 7-42 MB (~130 MB): v2.5_best pr and txn for Dec 2021 and Jan 2022,
v2.5 pr for Dec 2021, and v2.5_best pr for Nov 2026.

Checks:
1. months on the server per version and variable (listing);
2. v2.5_best across a change of subversion (Dec 2021 v2.5, Jan 2022 R1): the composition is
   recorded month by month, and Dec 2021 of best equals v2.5 itself;
3. NRT through best (Nov 2026);
4. requested vs received, daily coverage, units, missing values in the box;
5. cache reuse with the network blocked; the CF file and its provenance record.
"""
import json
import sys
from pathlib import Path

import numpy as np

from forkairos import Domain, provenance
from forkairos.adapters import cr2met

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
CACHE = OUT / "cache"
dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")
res = {"availability": {}}
for v in cr2met.VERSIONS:
    for var in cr2met.AVAILABLE[v]:
        months = cr2met.availability(v, var)
        res["availability"][f"{v}/{var}"] = [months[0], months[-1], len(months)] if months else None

best, pb = cr2met.fetch(dom, "2021-12-01", "2022-01-31", "v2.5_best", ["pr", "txn"], CACHE)
v25, _ = cr2met.fetch(dom, "2021-12-01", "2021-12-31", "v2.5", ["pr"], CACHE)
nrt, pn = cr2met.fetch(dom, "2026-11-01", "2026-11-30", "v2.5_best", ["pr"], CACHE)
res["best_composition"] = pb.config["composition_by_month"]
res["best_nov_2026"] = pn.config["composition_by_month"]
res["best_dec_2021_equals_v2.5"] = float(np.abs(best.pr.sel(time=v25.time) - v25.pr).max())
res["received"] = {"variables": sorted(best.data_vars), "sizes": dict(best.sizes),
                   "first": str(best.time.values[0])[:10], "last": str(best.time.values[-1])[:10],
                   "units": {v: best[v].attrs.get("units") for v in best.data_vars},
                   "nan_in_box": {v: int(best[v].isnull().sum()) for v in best.data_vars},
                   "lat": [float(best.lat.min()), float(best.lat.max())],
                   "lon": [float(best.lon.min()), float(best.lon.max())],
                   "pr_box_mean_mm": round(float(best.pr.mean(["lat", "lon"]).sum()), 1),
                   "tmin_range": [round(float(best.tmin.min()), 1), round(float(best.tmin.max()), 1)],
                   "tmax_range": [round(float(best.tmax.min()), 1), round(float(best.tmax.max()), 1)]}


class NoNetwork:
    def get(self, *a, **k):
        raise RuntimeError("network blocked")


again, _ = cr2met.fetch(dom, "2021-12-01", "2022-01-31", "v2.5_best", ["pr", "txn"], CACHE, session=NoNetwork())
p = cr2met.write(best, OUT / "cr2met_best_yeso.nc", pb)
res["cache_and_file"] = {"offline_identical": bool(again.identical(best)),
                         "provenance_problems": provenance.check(p, full=True),
                         "inputs_recorded": len(json.loads(provenance.record_path(p).read_text())["inputs"])}
print(json.dumps(res, indent=1, default=str))
