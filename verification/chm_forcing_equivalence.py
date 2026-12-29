"""Case chm_equivalence (verification/README.md): the forcing forkairos writes for CHM 1.5,
compared value by value with the forcing CHM 1.5.4 already ran with.

SnowDA7 converted M. Courard's HRES-MBCn forcing (md5 d51bd91ebafd690f9e0b8a49ac91991f) to
CF for CHM 1.5 by changing names and metadata only (SnowDA7 docs/FORZANTE.md); chm-da ran CHM
1.5.4 with it (open loop, July 2020). Here the same original goes through forkairos (local
adapter, product hres_mbcn_courard, CHM writer) and each variable is compared with the
original at the same cell and the same instant. Offline.

    python verification/chm_forcing_equivalence.py HRES_ORIGINAL OUT_DIR [START END]
"""
import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

from forkairos import Domain
from forkairos.adapters import local
from forkairos.writers import chm

src_path, out = Path(sys.argv[1]), Path(sys.argv[2])
start, end = (sys.argv[3], sys.argv[4]) if len(sys.argv) > 4 else ("2020-07-01", "2020-07-31")
orig = xr.open_dataset(src_path)
lat = orig["gridlat_0"].values[:, 0]
lon = orig["gridlon_0"].values[0, :]
# the whole grid of the file (cells whose centres fall in the box)
dom = Domain.from_bbox((float(lon.min()) - 0.01, float(lat.min()) - 0.01, float(lon.max()) + 0.01,
                        float(lat.max()) + 0.01), crs="EPSG:4326", name="hres_whole")
f = local.fetch(src_path, "hres_mbcn_courard", dom, start, end)
path = chm.write(f.ds, out / "forcing_chm.nc", f.provenance, undefined_direction="persist")
w = xr.open_dataset(path)

o = orig.rename({"datetime": "time", "HGT_P0_L1_GST": "z"}).assign_coords(
    ygrid_0=("ygrid_0", lat), xgrid_0=("xgrid_0", lon)).rename({"ygrid_0": "latitude", "xgrid_0": "longitude"})
o = o.sel(time=w.time, latitude=w.latitude, longitude=w.longitude, method="nearest", tolerance=1e-4)
res = {"period": [str(w.time.values[0])[:16], str(w.time.values[-1])[:16]], "sizes": dict(w.sizes),
       "time_stamps_equal": bool((o.time.values == w.time.values).all()),
       "variables": {}, "only_in_forkairos": sorted(set(w.data_vars) - set(o.data_vars)),
       "only_in_original": sorted(set(o.data_vars) - set(w.data_vars) - {"gridlat_0", "gridlon_0"}),
       "attributes": {v: {"forkairos": {k: w[v].attrs.get(k) for k in ("standard_name", "units")}}
                      for v in w.data_vars}}
for v in sorted(set(w.data_vars) & set(o.data_vars)):
    a, b = w[v].values.astype("float64"), o[v].values.astype("float64")
    d = np.abs(a - b)
    res["variables"][v] = {"max_abs_diff": float(np.nanmax(d)), "mean_abs_diff": float(np.nanmean(d)),
                           "scale_mean_abs": float(np.nanmean(np.abs(b))),
                           "nan_forkairos": int(np.isnan(a).sum()), "nan_original": int(np.isnan(b).sum())}
res["provenance_notes"] = [n for n in f.provenance.notes if "vw_dir" in n or "lapse" in n]
print(json.dumps(res, indent=1, default=str))
