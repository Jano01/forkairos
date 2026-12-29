"""Case wrf_saag_live (verification/README.md): WRF-SAAG from NCAR GDEX, El Yeso, one rainy day.

    python verification/providers_wrf_saag.py OUT_DIR [DAY] > wrf_saag_live.json

Network: data.gdex.ucar.edu, public, no key, HTTPS byte ranges. Volume (29-dic-2026 estimate):
the latitude/longitude of the grid once (~8 MB); the day with tas, pr and rsds (25 hours x
~4.9 MB, ~120 MB); five hours with the precipitation control fields and eight with the
shortwave ones (~60 MB). Nothing else is downloaded.

Checks:
1. access mechanisms that answer now;
2. grid: the Lambert coordinates of forkairos against XLAT/XLONG of the files;
3. the day through the adapter: requested vs received, coverage, units, validation, missing values;
4. conventions of the accumulated fields:
   - precipitation window: in the wettest 3 hours (night, below freezing), PREC_ACC_NC at
     stamp t against the growth of the snow water equivalent SNOW from t-1 to t and from t to
     t+1; and against the land-model input ACRAINLSM + ACSNOWLSM at the same stamp;
   - shortwave: around solar noon, the hourly mean from ACSWDNB against the mean of the
     instantaneous SWDOWN at the two ends of the same hour, of the hour before and after;
   - wind rotation: the angle of COSALPHA/SINALPHA against the direction of the grid x axis
     measured from XLAT/XLONG of neighbouring cells;
5. cache reuse with the network blocked; provenance and the intermediate round trip.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import Domain, io, provenance, schema
from forkairos.adapters import wrf_saag as w

OUT = Path(sys.argv[1])
DAY = sys.argv[2] if len(sys.argv) > 2 else "2020-07-04"
OUT.mkdir(parents=True, exist_ok=True)
CACHE = OUT / "cache"
dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719", name="D011")
res = {"day": DAY, "access": w.access_status()}

src = w.HttpSource()
with xr.open_dataset(w.latlon_cache(CACHE, src)) as ll:
    lat, lon = ll["XLAT"].values, ll["XLONG"].values
win = w.window_for(dom, lat, lon)
j0, j1, i0, i1 = win
from pyproj import Transformer
tr = Transformer.from_crs("EPSG:4326", w.crs_proj4(), always_xy=True)
xx, yy = tr.transform(lon[j0:j1, i0:i1], lat[j0:j1, i0:i1])
y, x = w.grid_xy(np.arange(j0, j1), np.arange(i0, i1))
res["grid"] = {"window_rows_cols": list(win), "cells": [j1 - j0, i1 - i0],
               "max_error_m_x": round(float(np.abs(xx - x[None, :]).max()), 2),
               "max_error_m_y": round(float(np.abs(yy - y[:, None]).max()), 2)}

# 3. the day through the adapter
want = ["tas", "pr", "rsds"]
reqs = w.plan(dom, DAY, DAY, want, CACHE, src)
res["estimate_MB"] = w.traffic_mb(reqs)
f = w.fetch(dom, DAY, DAY, want, CACHE, src, max_mb=400)
ds = f.ds
rep = schema.validate(ds)
t = pd.DatetimeIndex(ds.time.values)
res["day_fetch"] = {"download": f.provenance.config["download"], "sizes": dict(ds.sizes),
                    "variables": sorted(v for v in ds.data_vars), "first": str(t[0]), "last": str(t[-1]),
                    "coverage": [ds.attrs.get(k) for k in schema.COVERAGE_ATTRS],
                    "validation": [str(i) for i in rep.issues],
                    "units": {v: ds[v].attrs.get("units") for v in ds.data_vars},
                    "nan": {v: int(ds[v].isnull().sum()) for v in ds.data_vars},
                    "pr_mm_day_mean": round(float(ds.pr.sum("time").mean()) * 3600, 2),
                    "tas_range_C": [round(float(ds.tas.min()) - 273.15, 1), round(float(ds.tas.max()) - 273.15, 1)],
                    "rsds_max": round(float(ds.rsds.max()), 1), "rsds_min": round(float(ds.rsds.min()), 2),
                    "orog_range": [round(float(ds.orog.min())), round(float(ds.orog.max()))]}

# 4. conventions of the accumulated fields
def control(stamps, names, tag):
    out = {}
    for s in stamps:
        target = OUT / "control" / f"{tag}_{s:%Y%m%d%H}.nc"
        if not target.exists():
            fields, _ = src.read(w.hourly_path(s), names, win)
            target.parent.mkdir(parents=True, exist_ok=True)
            xr.Dataset({n: (("j", "i"), a) for n, a in fields.items()}).to_netcdf(target)
        with xr.open_dataset(target) as h:
            out[s] = h.load()
    return out


rmse = lambda a, b: float(np.sqrt(np.mean((a - b) ** 2)))    # noqa: E731
# precipitation: in the wettest 3 hours (night, below freezing: no melt) the snow water
# equivalent SNOW grows by the snowfall of the hour; PREC_ACC_NC at t is compared with the
# growth of SNOW from t-1 to t (the hour ending at t) and from t to t+1 (the hour starting at t).
# ACRAINLSM + ACSNOWLSM (the precipitation given to the land model) is compared at the same stamp.
hourly = ds.pr.mean(["y", "x"]).to_series() * 3600
wet = hourly.rolling(3).sum().idxmax()                       # end of the wettest 3 hours
stamps = pd.date_range(wet - pd.Timedelta("3h"), wet + pd.Timedelta("1h"), freq="h")   # 5 files
raw = control(stamps, ["PREC_ACC_NC", "SNOW_ACC_NC", "ACRAINLSM", "ACSNOWLSM", "SNOW", "T2"], "pr")
pacc = np.stack([raw[s].PREC_ACC_NC.values for s in stamps])
lsm = np.stack([raw[s].ACRAINLSM.values + raw[s].ACSNOWLSM.values for s in stamps])
swe = np.stack([raw[s].SNOW.values for s in stamps])
dswe = np.diff(swe, axis=0)                                   # growth from s[k-1] to s[k], k = 1..4
res["precipitation_timing"] = {
    "stamps": [str(s) for s in stamps],
    "T2_max_C": round(float(np.max([raw[s].T2.values for s in stamps])) - 273.15, 1),
    "basin_mean_mm_PREC_ACC_NC": [round(float(v.mean()), 3) for v in pacc],
    "basin_mean_mm_SNOW_ACC_NC": [round(float(raw[s].SNOW_ACC_NC.values.mean()), 3) for s in stamps],
    "basin_mean_mm_SNOW_growth_to_stamp": [None] + [round(float(v.mean()), 3) for v in dswe],
    "max_abs_PREC_ACC_minus_LSM_input_same_stamp": round(float(np.abs(pacc - lsm).max()), 3),
    "rmse_PREC_ACC_t_vs_SNOW_growth_t-1_to_t": round(rmse(pacc[1:], dswe), 3),
    "rmse_PREC_ACC_t_vs_SNOW_growth_t_to_t+1": round(rmse(pacc[1:-1], dswe[1:]), 3),
}
# shortwave: around solar noon (16:40 UTC at 70 W), the hourly mean from the bucket difference
# ACSWDNB(t) - ACSWDNB(t-1) against the mean of the instantaneous SWDOWN at the two ends of
# the same hour, and of the hour before and after.
day = pd.Timestamp(DAY)
sw = pd.date_range(day + pd.Timedelta("13h"), day + pd.Timedelta("20h"), freq="h")     # 8 files
rs = control(sw, ["SWDOWN", "ACSWDNB", "I_ACSWDNB"], "sw")
tot = np.stack([rs[s].ACSWDNB.values.astype("float64") + rs[s].I_ACSWDNB.values * 1e9 for s in sw])
mean_acc = np.diff(tot, axis=0) / 3600.0                      # hour ending at sw[k], k = 1..7
inst = np.stack([rs[s].SWDOWN.values for s in sw])
ends = (inst[:-1] + inst[1:]) / 2                              # same hours
res["shortwave_timing"] = {"stamps": [str(s) for s in sw[1:]],
                           "acc_hour_mean_basin": [round(float(v.mean()), 1) for v in mean_acc],
                           "swdown_ends_mean_basin": [round(float(v.mean()), 1) for v in ends],
                           "rmse_same_hour": round(rmse(mean_acc, ends), 2),
                           "rmse_acc_vs_hour_before": round(rmse(mean_acc[1:], ends[:-1]), 2),
                           "rmse_acc_vs_hour_after": round(rmse(mean_acc[:-1], ends[1:]), 2)}
# wind: the direction of the grid x axis, measured from XLAT/XLONG of neighbouring cells
# (counter-clockwise from local east), against the angle of COSALPHA/SINALPHA. If they are
# equal, a grid-relative vector (U, V) is (U cos a - V sin a, U sin a + V cos a) in east/north,
# which is the rotation of the adapter.
with xr.open_dataset(reqs[0].target) as st:
    lat, lon = st["XLAT"].values.squeeze(), st["XLONG"].values.squeeze()
    sa, ca = st["SINALPHA"].values.squeeze(), st["COSALPHA"].values.squeeze()
d_east = np.radians(np.diff(lon, axis=1)) * np.cos(np.radians((lat[:, 1:] + lat[:, :-1]) / 2))
theta = np.degrees(np.arctan2(np.radians(np.diff(lat, axis=1)), d_east))
alpha = np.degrees(np.arctan2((sa[:, 1:] + sa[:, :-1]) / 2, (ca[:, 1:] + ca[:, :-1]) / 2))
res["wind_rotation"] = {"x_axis_angle_deg_from_coordinates": [round(float(theta.min()), 3), round(float(theta.max()), 3)],
                        "alpha_deg_from_file": [round(float(alpha.min()), 3), round(float(alpha.max()), 3)],
                        "max_abs_diff_deg_same_sign": round(float(np.abs(theta - alpha).max()), 4),
                        "max_abs_diff_deg_opposite_sign": round(float(np.abs(theta + alpha).max()), 4)}


# 5. cache reuse with the network blocked, provenance, intermediate round trip
class Blocked(w.HttpSource):
    def _layout(self, *a, **k):
        raise RuntimeError("network blocked")


f2 = w.fetch(dom, DAY, DAY, want, CACHE, Blocked())
p = io.write_intermediate(f2.ds, OUT / "wrf_saag_day.nc", f2.provenance)
back = io.open_intermediate(p).load()
res["cache_and_format"] = {
    "offline_fetch_identical": bool(f2.ds.identical(ds)),
    "provenance_problems": provenance.check(p, full=True),
    "roundtrip_max_diff": {v: float(np.nanmax(np.abs(back[v].values - ds[v].values.astype("float32"))))
                           for v in ds.data_vars},
    "crs_written": "crs" in xr.open_dataset(p, decode_coords=False).variables}
print(json.dumps(res, indent=1, default=str))
