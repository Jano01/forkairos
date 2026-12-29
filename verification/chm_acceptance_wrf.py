"""Case chm_acceptance_wrf (verification/README.md): a CHM forcing prepared from WRF-SAAG by
forkairos v0.3, for a functional run of CHM 1.5.4 on the El Yeso mesh.

    python verification/chm_acceptance_wrf.py OUT [START=2020-06-17 END=2020-06-19] [--clip-hurs-for-test]

The box covers the CHM mesh (EY_16dir_T15_V2_perm_mesh, -33.97..-33.22, -70.38..-69.72) with
margin. WRF-SAAG is fetched in its native Lambert grid, resampled to 0.04 degree with
forkairos.regrid (precipitation by exact overlap), and written with a constant lapse rate of
0.0065 K/m: WRF-SAAG has no pressure levels here. Network: data.gdex.ucar.edu, about 0.44 GB
per day (whole chunks). The run checks format compatibility only, not the quality of WRF-SAAG.

WRF-SAAG's Q2 can be supersaturated with respect to T2 in cold, stable hours at altitude (hurs
over liquid water above 105 %), and forkairos' validation then refuses the file. The diagnosis is
always recorded. --clip-hurs-for-test clips hurs to 100 % in THIS SCRIPT ONLY, so that the CHM format
test can go on; it is written in the provenance and the result as a test adjustment. forkairos
itself does not clip: how to treat this is the user's decision.
"""
import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

from forkairos import Domain, regrid
from forkairos.adapters import wrf_saag as W
from forkairos.provenance import md5
from forkairos.writers import chm

CLIP = "--clip-hurs-for-test" in sys.argv
args = [a for a in sys.argv[1:] if a != "--clip-hurs-for-test"]
OUT = Path(args[0])
START = args[1] if len(args) > 1 else "2020-06-17"
END = args[2] if len(args) > 2 else "2020-06-19"
OUT.mkdir(parents=True, exist_ok=True)

dom = Domain.from_bbox((-70.45, -34.05, -69.65, -33.15), crs="EPSG:4326", name="EY_mesh")
want = ["tas", "hurs", "pr", "uas", "vas", "rsds", "rlds", "ps"]
f = W.fetch(dom, START, END, want, OUT / "cache", max_mb=1500)
nat = f.ds
h, t = nat["hurs"], nat["tas"]
over = (h > 105).values
diag = {"hurs_native_range": [float(h.min()), float(h.max())], "values": int(h.size),
        "above_100": int((h > 100).sum()), "above_105": int(over.sum()),
        "tas_C_where_above_105": [float(t.values[over].min() - 273.15), float(t.values[over].max() - 273.15)] if over.any() else None,
        "orog_m_where_above_105": [float(nat["orog"].values[over.any(axis=0)].min()),
                                   float(nat["orog"].values[over.any(axis=0)].max())] if over.any() else None,
        "origin": "WRF-SAAG Q2 supersaturated with respect to T2 (checked by hand from Q2, T2, PSFC); "
                  "not introduced by forkairos"}
g = regrid.LatLonGrid(0.04, 0.5, "0.04°")
ds = regrid.regrid(nat, g)
f.provenance.notes.append(
    f"Resampled from {nat.sizes['y']} x {nat.sizes['x']} WRF-SAAG cells to {ds.sizes['lat']} x {ds.sizes['lon']} "
    "cells of 0.04 degree (precipitation by the exact overlap in the source projection, the rest bilinear): "
    "no detail added. t_lapse_rate constant 0.0065 K/m (WRF-SAAG has no pressure levels here)")
if CLIP:
    n = int((ds["hurs"] > 100).sum())
    ds["hurs"] = ds["hurs"].clip(max=100.0)
    f.provenance.notes.append(f"TEST ONLY (verification/chm_acceptance_wrf.py --clip-hurs-for-test): hurs clipped "
                              f"to 100 % in {n} values; not a forkairos method")
    diag["test_clip"] = {"clipped_values_after_regrid": n}
try:
    path = chm.write(ds, OUT / "forcing_chm_wrf.nc", f.provenance, lapse_rate=0.0065, undefined_direction="persist")
except ValueError as e:
    res = {"period": [START, END], "hurs_diagnosis": diag, "written": False, "refused_by_validation": str(e)}
    (OUT / "chm_acceptance_wrf.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))
    sys.exit(1)

w = xr.open_dataset(path)
lat, lon = w["latitude"].values, w["longitude"].values
res = {"period": [START, END], "hurs_diagnosis": diag, "written": True, "download": f.provenance.config.get("download"),
       "native_sizes": {"y": nat.sizes["y"], "x": nat.sizes["x"]}, "chm_sizes": dict(w.sizes),
       "lat_range": [float(lat.min()), float(lat.max())], "lon_range": [float(lon.min()), float(lon.max())],
       "covers_mesh": bool(lat.min() < -33.97 and lat.max() > -33.22 and lon.min() < -70.38 and lon.max() > -69.72),
       "time": [str(w.time.values[0])[:16], str(w.time.values[-1])[:16], int(w.sizes["time"])],
       "variables": {v: {"units": w[v].attrs.get("units"), "min": float(np.nanmin(w[v])),
                         "max": float(np.nanmax(w[v])), "nan": int(np.isnan(w[v].values).sum())}
                     for v in sorted(w.data_vars)},
       "md5": md5(path), "size_MB": round(path.stat().st_size / 1e6, 2)}
w.close()
(OUT / "chm_acceptance_wrf.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print(json.dumps(res, indent=1))
sys.exit(0 if res["covers_mesh"] and not any(v["nan"] for v in res["variables"].values()) else 1)
