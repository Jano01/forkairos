"""Case om_conventions (verification/README.md): Open-Meteo ERA5 against ERA5 from ARCO
on the same 0.25 deg nodes, El Yeso, 1-6 Jul 2020.

Checks the time convention of the accumulated variables (pr, rsds: value at a stamp = the
preceding hour), the basis of relative_humidity_2m (over liquid water or over ice) and how far
Open-Meteo's surface_pressure is from ERA5's sp.

    python verification/providers_open_meteo.py OUT_DIR ARCO_CACHE > om_conventions.json

Network: Open-Meteo archive API, free, no key; 6 days x a few nodes (a few hundred kB). The
answers are cached in OUT_DIR/om_cache, so a second run is offline. ARCO ERA5 must be cached
already (the El Yeso case of integration_offline.py uses the same files).
"""
import json
import sys

import numpy as np
import xarray as xr

from forkairos import Domain
from forkairos.adapters import era5_arco
from forkairos.adapters import open_meteo as om
from forkairos.units import ifs_saturation, saturation_vapour_pressure
from forkairos.units import relative_humidity_from_dewpoint as rh_magnus

OUT, CACHE = sys.argv[1], sys.argv[2]


def arco_cached(dom, start, end):
    reqs = era5_arco.plan(dom, start, end, cache_dir=CACHE)
    for r in reqs:          # caches written before F02: the closing stamp is in the next whole day
        whole = r.target.with_name(r.target.name.replace("_00h", ""))
        if "_00h_" in r.target.name and not r.target.exists() and whole.exists():
            r.target = whole
    return era5_arco.from_files(reqs, domain=None, start=start, end=end)


dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")
a = arco_cached(dom, "2020-07-01", "2020-07-06").ds
# tdps asked explicitly: the default variables derive it from hurs, which would make the check circular
o = om.fetch(dom, "2020-07-01", "2020-07-06", "era5", variables=["tas", "tdps", "hurs", "pr", "rsds", "sfcWind", "ps"],
             cache_dir=OUT + "/om_cache").ds
res = {"om_sizes": dict(o.sizes), "arco_sizes": dict(a.sizes),
       "om_coverage": [o.attrs.get(k) for k in ("time_coverage_start", "time_coverage_end")],
       "om_orog": o.orog.values.round(0).tolist(), "arco_orog": a.orog.values.round(0).tolist()}
o2 = o.sel(lat=a.lat, lon=a.lon, method="nearest")
t = np.intersect1d(o2.time.values, a.time.values)
res["common_times"] = len(t)
for v in ("tas", "tdps", "hurs", "pr", "rsds", "sfcWind", "ps"):
    x, y = o2[v].sel(time=t), a[v].sel(time=t)
    d = {"max_abs_diff": round(float(abs(x - y).max()), 3), "mean_diff": round(float((x - y).mean()), 3),
         "scale": round(float(abs(y).mean()), 3)}
    if v in ("pr", "rsds"):           # same stamp vs shifted one hour either way
        for lag in (-1, 1):
            d[f"max_abs_diff_shift{lag:+d}h"] = round(float(abs(x - a[v].shift(time=lag).sel(time=t)).max(skipna=True)), 3)
    res[v] = d
calc = rh_magnus(o["tas"], o["tdps"])
res["om_hurs_vs_magnus_water"] = {"max_abs_diff_pct": round(float(abs(o["hurs"] - calc).max()), 2),
                                  "mean_diff_pct": round(float((o["hurs"] - calc).mean()), 3),
                                  "hours_below_-10C_fraction": round(float((o["tas"] < 263.15).mean()), 3)}
ice = 100 * saturation_vapour_pressure(o["tdps"]) / ifs_saturation(o["tas"], "ice")
res["om_hurs_vs_ice_basis_max_abs_diff_pct"] = round(float(abs(o["hurs"] - ice).max()), 2)
dp = o2["ps"].sel(time=t) - a["ps"].sel(time=t)
res["ps_diff_per_cell_mean_Pa"] = dp.mean("time").round(1).values.tolist()
res["ps_diff_per_cell_std_Pa"] = dp.std("time").round(1).values.tolist()
res["ps_diff_max_abs_Pa"] = round(float(abs(dp).max()), 1)
res["ps_diff_corr_with_tas"] = round(float(xr.corr(dp, a["tas"].sel(time=t))), 2)
print(json.dumps(res, indent=1))
