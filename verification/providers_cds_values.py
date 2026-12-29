"""Case cds_live, values only (verification/README.md): the day the CDS returned, raw, against
ERA5 from ARCO already in the cache, when the altitude request (orog) is still queued.

    python verification/providers_cds_values.py CDS_DAY_FILE ARCO_CACHE [DAY=2020-07-03]

CDS_DAY_FILE is the NetCDF era5.fetch left in its cache (t2m, tp; valid_time). Without orog the
intermediate format cannot be built, so this compares the raw fields: t2m (K) with ARCO tas, and
tp (m in the hour ending at the stamp) as kg m-2 s-1 with ARCO pr, at the same cells and stamps.
Offline. Prints JSON.
"""
import json
import sys

import numpy as np
import xarray as xr

from forkairos import Domain
from forkairos.adapters import era5_arco

path, CACHE = sys.argv[1], sys.argv[2]
DAY = sys.argv[3] if len(sys.argv) > 3 else "2020-07-03"
cds = xr.open_dataset(path).rename({"valid_time": "time", "latitude": "lat", "longitude": "lon"})

dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")
reqs = era5_arco.plan(dom, DAY, DAY, cache_dir=CACHE)
for r in reqs:          # caches from before F02: the closing stamp is in the next whole-day file
    whole = r.target.with_name(r.target.name.replace("_00h", ""))
    if "_00h_" in r.target.name and not r.target.exists() and whole.exists():
        r.target = whole
arco = era5_arco.from_files(reqs, domain=None, start=DAY, end=DAY).ds

res = {"day": DAY, "stamps": [str(arco.time.values[0])[:16], str(arco.time.values[-1])[:16], int(arco.sizes["time"])],
       "cells": int(cds.sizes["lat"] * cds.sizes["lon"]), "against_arco": {}}
pairs = {"tas": cds["t2m"].astype("float64"), "pr": cds["tp"].astype("float64") * 1000.0 / 3600.0}
for v, a in pairs.items():
    a = a.sel(time=arco.time, lat=arco.lat, lon=arco.lon, method="nearest", tolerance=1e-6)
    b = arco[v].astype("float64")
    d = np.abs(a.values - b.values)
    res["against_arco"][v] = {"max_abs_diff": float(d.max()), "mean_abs": float(np.abs(b.values).mean()),
                              "same_stamps": bool((a.time.values == b.time.values).all())}
    # one hour shifted, to show the window is not off by one
    s = a.shift(time=1).values[1:] - b.values[1:]
    res["against_arco"][v]["max_abs_diff_shifted_1h"] = float(np.nanmax(np.abs(s)))
print(json.dumps(res, indent=1))
