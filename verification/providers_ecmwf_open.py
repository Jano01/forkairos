"""Case eod_conventions (verification/README.md): one real day of ECMWF Open Data with one
pressure level, El Yeso. Checks the steps received (eight 3-hour steps), the coverage
attributes, and the GRIB keys of the relative humidity on levels (paramId 157).

    python verification/providers_ecmwf_open.py OUT_DIR [DAY] > eod_conventions.json

Network: data.ecmwf.int, free, no key. Volume of the check of 29-dic-2026 (day 2025-07-01,
700 hPa): 99 byte-range requests, 65.8 MB. Open Data keeps only recent runs on its server: pick
a day still published (DAY, default 2025-07-01, may have to move forward).
"""
import json
import sys

import eccodes
import pandas as pd

from forkairos import Domain
from forkairos.adapters import ecmwf_open as E

OUT = sys.argv[1]
DAY = sys.argv[2] if len(sys.argv) > 2 else "2025-07-01"
base = E.http_getter()
stats = {"requests": 0, "bytes": 0}


def counting(path, rng=None):
    b = base(path, rng)
    stats["requests"] += 1
    stats["bytes"] += len(b)
    return b


dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")
f = E.fetch(dom, DAY, DAY, cache_dir=OUT + "/cache", pressure_levels=[700], getter=counting)
ds = f.ds
res = {"sizes": dict(ds.sizes), "vars": sorted(ds.data_vars),
       "coverage": [ds.attrs.get(k) for k in ("time_coverage_start", "time_coverage_end", "time_coverage_resolution")],
       "times": [str(t)[:16] for t in ds.time.values], "hur_basis": ds.attrs.get("forkairos_hur_basis")}
run = pd.Timestamp(f"{DAY} 00:00")
path, index = E.read_index(counting, run, 3, "0p25", "oper")
ent = [e for e in index if e.get("param") == "r" and str(e.get("levelist")) == "700"][0]
h = eccodes.codes_new_from_message(counting(path, (ent["_offset"], ent["_offset"] + ent["_length"] - 1)))
res["grib_r"] = {k: eccodes.codes_get(h, k) for k in ("paramId", "shortName", "name", "units", "typeOfLevel", "level")}
for k in ("tablesVersion", "localTablesVersion"):
    try:
        res["grib_r"][k] = eccodes.codes_get(h, k)
    except Exception:  # noqa: BLE001
        pass
eccodes.codes_release(h)
res["download"] = {"requests": stats["requests"], "MB": round(stats["bytes"] / 2**20, 1)}
print(json.dumps(res, indent=1, default=str))
