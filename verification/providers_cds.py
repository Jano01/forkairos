"""Case cds_live (verification/README.md): ERA5 from the Copernicus CDS, one day, against
ERA5 from ARCO already in the cache.

    python verification/providers_cds.py OUT_DIR ARCO_CACHE [DAY] > cds_live.json

Needs the user's CDS key in ~/.cdsapirc (never read or printed here: cdsapi reads it). Two
requests (the day with the closing stamp, and the altitude), a few kB; the CDS queue can take
hours. The answers go to OUT_DIR/cache.
"""
import json
import sys
import time

import numpy as np

from forkairos import Domain, schema
from forkairos.adapters import era5, era5_arco

OUT, CACHE = sys.argv[1], sys.argv[2]
DAY = sys.argv[3] if len(sys.argv) > 3 else "2020-07-03"
VARS = ["tas", "pr"]
dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")

t0 = time.time()
cds = era5.fetch(dom, DAY, DAY, variables=VARS, cache_dir=OUT + "/cache")
rep = schema.validate(cds.ds)
res = {"day": DAY, "wall_time_min": round((time.time() - t0) / 60, 1), "sizes": dict(cds.ds.sizes),
       "times": [str(cds.ds.time.values[0])[:16], str(cds.ds.time.values[-1])[:16]],
       "coverage": [cds.ds.attrs.get(k) for k in schema.COVERAGE_ATTRS],
       "validation": [str(i) for i in rep.issues],
       "files_kB": [round(r.target.stat().st_size / 1024, 1) for r in era5.plan(dom, DAY, DAY, VARS, OUT + "/cache")]}

reqs = era5_arco.plan(dom, DAY, DAY, cache_dir=CACHE)
for r in reqs:          # caches from before F02: the closing stamp is in the next whole-day file
    whole = r.target.with_name(r.target.name.replace("_00h", ""))
    if "_00h_" in r.target.name and not r.target.exists() and whole.exists():
        r.target = whole
arco = era5_arco.from_files(reqs, domain=None, start=DAY, end=DAY).ds
res["against_arco"] = {}
for v in VARS + ["orog"]:
    a, b = cds.ds[v], arco[v].sel(lat=cds.ds.lat, lon=cds.ds.lon)
    d = np.abs(a.values - b.values)
    res["against_arco"][v] = {"same_times": bool("time" not in a.dims or a.time.equals(b.time)),
                              "max_abs_diff": float(d.max()), "scale": float(np.abs(b.values).mean())}
print(json.dumps(res, indent=1, default=str))
