"""Case arco_live (verification/README.md): ERA5 from Google's ARCO store, downloaded live,
against the copy of the same day already in the cache.

    python verification/providers_arco.py OUT_DIR ARCO_CACHE [DAY] > arco_live.json

Network: storage.googleapis.com, public, no key. Each chunk is one hour of the whole globe
(about 2.5 MB a surface field), so the volume is about 25 hours x 2 variables x 2.5 MB plus the
altitude: 130 MB for the default case (El Yeso D-011 box, 2020-07-03, tas and pr). The new
files go to OUT_DIR/cache; the existing cache is only read.
"""
import json
import sys

import numpy as np

from forkairos import Domain, schema
from forkairos.adapters import era5_arco

OUT, CACHE = sys.argv[1], sys.argv[2]
DAY = sys.argv[3] if len(sys.argv) > 3 else "2020-07-03"
VARS = ["tas", "pr"]
dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")

base = era5_arco.http_getter()
stats = {"requests": 0, "bytes": 0}


def counting(path):
    b = base(path)
    stats["requests"] += 1
    stats["bytes"] += len(b)
    return b


live = era5_arco.fetch(dom, DAY, DAY, variables=VARS, cache_dir=OUT + "/cache", getter=counting)
rep = schema.validate(live.ds)
res = {"day": DAY, "download": {"requests": stats["requests"], "MB": round(stats["bytes"] / 2**20, 1)},
       "sizes": dict(live.ds.sizes), "times": [str(live.ds.time.values[0])[:16], str(live.ds.time.values[-1])[:16]],
       "coverage": [live.ds.attrs.get(k) for k in schema.COVERAGE_ATTRS],
       "validation": [str(i) for i in rep.issues]}

# the same day from the cache (all variables, written on 23-dic-2026 by the app); caches from
# before F02 have the closing stamp in the next whole-day file
reqs = era5_arco.plan(dom, DAY, DAY, cache_dir=CACHE)
for r in reqs:
    whole = r.target.with_name(r.target.name.replace("_00h", ""))
    if "_00h_" in r.target.name and not r.target.exists() and whole.exists():
        r.target = whole
if all(r.target.exists() for r in reqs):
    cached = era5_arco.from_files(reqs, domain=None, start=DAY, end=DAY).ds
    res["against_cache"] = {}
    for v in VARS + ["orog"]:
        a, b = live.ds[v], cached[v]
        res["against_cache"][v] = {"same_coords": bool(a.lat.equals(b.lat) and a.lon.equals(b.lon)
                                                       and ("time" not in a.dims or a.time.equals(b.time))),
                                   "max_abs_diff": float(np.abs(a.values - b.values).max())}
else:
    res["against_cache"] = "the day is not in the cache"
print(json.dumps(res, indent=1, default=str))
