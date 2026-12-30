"""Checks of a CHM forcing prepared from WRF-SAAG against the raw WRF-SAAG files it came from
(case chm_acceptance_wrf, verification/README.md): precipitation units and timing, wind speed,
and the absence of corrections added by forkairos. Read with netCDF4 directly, not with the
adapter, so that the adapter is what is checked.

    python verification/wrf_forcing_checks.py CACHE RESULT_NC FORCING_NC [HRES_FORCING_NC] OUT_JSON

CACHE: the WRF-SAAG cache of the job (raw hourly window files, with saag_static_*.nc).
RESULT_NC: the app result (intermediate format, native grid). FORCING_NC: the CHM file written
from it. HRES_FORCING_NC (optional): another CHM forcing of the same hours, for the wind and
precipitation scale. Statistics are over the cells whose centre is inside the CHM mesh box
(-70.38..-69.72, -33.97..-33.22).
"""
import glob
import json
import sys
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
import xarray as xr

MESH = (-70.38, -33.97, -69.72, -33.22)
args = sys.argv[1:]
cache, result, forcing = Path(args[0]), Path(args[1]), Path(args[2])
hres = Path(args[3]) if len(args) == 5 else None
out = Path(args[-1])

with xr.open_dataset(forcing) as f:
    times = pd.DatetimeIndex(f.time.values)
    la, lo = np.meshgrid(f.latitude.values, f.longitude.values, indexing="ij")
    inside_f = (lo >= MESH[0]) & (lo <= MESH[2]) & (la >= MESH[1]) & (la <= MESH[3])
    fp = f["p"].values[:, inside_f]                       # mm per hour
    fu = f["u"].values[:, inside_f]

static = next(iter(glob.glob(str(cache / "saag_static_*.nc"))))
with netCDF4.Dataset(static) as s:
    xlat, xlon = s["XLAT"][:], s["XLONG"][:]
inside_r = (xlon >= MESH[0]) & (xlon <= MESH[2]) & (xlat >= MESH[1]) & (xlat <= MESH[3])
rp, ru = [], []
for t in times:
    path = next(iter(glob.glob(str(cache / f"saag_{t:%Y%m%d%H}_*.nc"))))
    with netCDF4.Dataset(path) as n:
        assert n.getncattr("stamp") == str(t), (path, t)
        rp.append(np.asarray(n["PREC_ACC_NC"][:])[inside_r])          # mm over the hour ending at the stamp
        ru.append(np.hypot(np.asarray(n["U10"][:]), np.asarray(n["V10"][:]))[inside_r])
rp, ru = np.array(rp), np.array(ru)


def stats(a):
    return {"max": float(a.max()), "p99": float(np.percentile(a, 99)), "mean": float(a.mean())}


rmean, fmean = rp.mean(axis=1), fp.mean(axis=1)
lag = {k: float(np.corrcoef(rmean[max(0, k):len(rmean) + min(0, k)], fmean[max(0, -k):len(fmean) - max(0, k)])[0, 1])
       for k in (-1, 0, 1)}
res = {
    "hours": [str(times[0]), str(times[-1]), len(times)],
    "cells_inside_mesh_box": {"raw_wrf": int(inside_r.sum()), "forcing": int(inside_f.sum())},
    "precipitation_mm_per_hour": {
        "raw_PREC_ACC_NC": stats(rp), "forcing_p": stats(fp),
        "total_mm_mean_of_cells": {"raw": float(rp.sum(axis=0).mean()), "forcing": float(fp.sum(axis=0).mean())},
        "correlation_of_hourly_box_means_by_lag_h": lag},
    "wind_speed_m_s": {"raw_hypot_U10_V10": stats(ru), "forcing_u": stats(fu)},
}
with xr.open_dataset(result) as r:
    hist = {v: r[v].attrs.get("forkairos_history", "") for v in r.data_vars}
res["result_histories"] = hist
res["corrections_in_result"] = sorted({c.split(":")[0].strip() for h in hist.values() for c in h.split("|") if h}
                                      & {"elevation", "terrain_radiation", "bias_corrected_external"})
rec = json.loads(forcing.with_name(forcing.name + ".json").read_text(encoding="utf-8"))
res["forcing_scaling_decisions"] = rec.get("scaling", [])
if hres is not None:
    with xr.open_dataset(hres) as h:
        h = h.sel(time=times)
        hl, ho = np.meshgrid(h.latitude.values, h.longitude.values, indexing="ij")
        ins = (ho >= MESH[0]) & (ho <= MESH[2]) & (hl >= MESH[1]) & (hl <= MESH[3])
        res["hres_same_hours"] = {"cells_inside_mesh_box": int(ins.sum()),
                                  "precipitation_mm_per_hour": stats(h["p"].values[:, ins]),
                                  "total_mm_mean_of_cells": float(h["p"].values[:, ins].sum(axis=0).mean()),
                                  "wind_speed_m_s": stats(h["u"].values[:, ins])}
out.write_text(json.dumps(res, indent=1), encoding="utf-8")
print(json.dumps(res, indent=1))
