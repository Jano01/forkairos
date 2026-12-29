"""Compare two CHM UGRID outputs (criterion A.3 of PROCEDURE.md), or check one alone (B.2-B.3).

    python3 compare_ugrid.py RESULT.nc [REFERENCE.nc] [--vars swe,snowdepthavg_vert] [--json OUT]

With a reference: same mesh faces, same times, and per variable the maximum absolute
difference and the number of differing values (exactly equal is the expectation, since only the
forcing file changed). Alone: NaN count, negative SWE, and the largest one-step SWE change.
Exit 0 when the comparison or the checks pass.
"""
import argparse
import json
import sys

import numpy as np
import xarray as xr

ap = argparse.ArgumentParser()
ap.add_argument("result")
ap.add_argument("reference", nargs="?")
ap.add_argument("--vars", default="swe,snowdepthavg_vert")
ap.add_argument("--json")
a = ap.parse_args()
names = a.vars.split(",")

r = xr.open_dataset(a.result)
out = {"result": a.result, "times": [str(r.time.values[0])[:16], str(r.time.values[-1])[:16], int(r.sizes["time"])],
       "variables": {}}
ok = True
if a.reference:
    f = xr.open_dataset(a.reference)
    out["reference"] = a.reference
    out["same_times"] = bool(r.sizes["time"] == f.sizes["time"] and (r.time.values == f.time.values).all())
    out["same_sizes"] = {k: [int(r.sizes[k]), int(f.sizes.get(k, -1))] for k in r.sizes}
    ok = out["same_times"] and all(x == y for x, y in out["same_sizes"].values())
    for v in names:
        x, y = r[v].values.astype("float64"), f[v].values.astype("float64")
        d = np.abs(x - y)
        same_nan = bool((np.isnan(x) == np.isnan(y)).all())
        out["variables"][v] = {"max_abs_diff": float(np.nanmax(d)) if np.isfinite(d).any() else 0.0,
                               "n_different": int(np.nansum(d > 0)), "n_values": int(x.size),
                               "same_nan": same_nan, "max_value": float(np.nanmax(y))}
        ok &= same_nan
    out["identical"] = bool(ok and all(s["n_different"] == 0 for s in out["variables"].values()))
else:
    for v in names:
        x = r[v].values.astype("float64")
        s = {"nan": int(np.isnan(x).sum()), "min": float(np.nanmin(x)), "max": float(np.nanmax(x))}
        if v == "swe":
            s["negative"] = int((x < 0).sum())
            s["max_step_increase"] = float(np.nanmax(np.diff(x, axis=0)))
            s["mean_first_last"] = [float(np.nanmean(x[0])), float(np.nanmean(x[-1]))]
        ok &= s["nan"] == 0 and s.get("negative", 0) == 0
        out["variables"][v] = s
out["pass"] = bool(ok)
txt = json.dumps(out, indent=1)
print(txt)
if a.json:
    open(a.json, "w").write(txt)
sys.exit(0 if ok else 1)
