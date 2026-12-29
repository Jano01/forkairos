"""Case chm_equivalence (verification/README.md): the CHM forcing forkairos writes, compared
(1) with the original HRES-MBCn forcing and (2) with the CF forcing CHM 1.5.4 actually ran with.

    python verification/chm_forcing_equivalence.py HRES_ORIGINAL OUT_DIR [--start S --end E]
           [--reference CF_FILE_CHM_RAN_WITH]

(1) The original (md5 d51bd91ebafd690f9e0b8a49ac91991f, format of CHM 1.4) goes through forkairos
    (local adapter, product hres_mbcn_courard, CHM writer); each variable is compared with the
    original at the same cell and instant, with the tolerances of chm_compare.py.
(2) With --reference, the written file is compared with the CF file CHM 1.5.4 read in chm-da or
    SnowDA7 (SnowDA7 data/forcings/forz_ECMWF_ElYeso_cf.nc, md5 fa3ad8bca07ad1df7590556a3c0526b8)
    by chm_compare.compare: what CHM reads, with explicit tolerances and a verdict.

Without --reference, the direct equivalence is NOT established: only (1) is.
Exit status 0 when every comparison run passes, 1 otherwise. Offline.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chm_compare import ATOL, RTOL, compare  # noqa: E402

from forkairos import Domain  # noqa: E402
from forkairos.adapters import local  # noqa: E402
from forkairos.provenance import md5  # noqa: E402
from forkairos.writers import chm  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("original")
ap.add_argument("out")
ap.add_argument("--start", default="2020-07-01")
ap.add_argument("--end", default="2020-07-31")
ap.add_argument("--reference")
args = ap.parse_args()
src_path, out = Path(args.original), Path(args.out)

orig = xr.open_dataset(src_path)
lat = orig["gridlat_0"].values[:, 0]
lon = orig["gridlon_0"].values[0, :]
dom = Domain.from_bbox((float(lon.min()) - 0.01, float(lat.min()) - 0.01, float(lon.max()) + 0.01,
                        float(lat.max()) + 0.01), crs="EPSG:4326", name="hres_whole")
f = local.fetch(src_path, "hres_mbcn_courard", dom, args.start, args.end)
path = chm.write(f.ds, out / "forcing_chm.nc", f.provenance, undefined_direction="persist")
w = xr.open_dataset(path)

# (1) against the original
o = orig.rename({"datetime": "time", "HGT_P0_L1_GST": "z"}).assign_coords(
    ygrid_0=("ygrid_0", lat), xgrid_0=("xgrid_0", lon)).rename({"ygrid_0": "latitude", "xgrid_0": "longitude"})
o = o.sel(time=w.time, latitude=w.latitude, longitude=w.longitude, method="nearest", tolerance=1e-4)
orig_res = {"original_md5": md5(src_path), "period": [str(w.time.values[0])[:16], str(w.time.values[-1])[:16]],
            "sizes": dict(w.sizes), "time_stamps_equal": bool((o.time.values == w.time.values).all()),
            "variables": {}, "only_in_forkairos": sorted(set(w.data_vars) - set(o.data_vars)),
            "only_in_original": sorted(set(o.data_vars) - set(w.data_vars) - {"gridlat_0", "gridlon_0"})}
ok1 = orig_res["time_stamps_equal"] and not orig_res["only_in_forkairos"] and not orig_res["only_in_original"]
for v in sorted(set(w.data_vars) & set(o.data_vars)):
    a, b = w[v].values.astype("float64"), o[v].values.astype("float64")
    d = np.abs(a - b)
    within = bool((np.isnan(a) == np.isnan(b)).all() and np.nanmax(d - (ATOL + RTOL * np.abs(b))) <= 0)
    ok1 &= within
    orig_res["variables"][v] = {"max_abs_diff": float(np.nanmax(d)), "within_tolerance": within,
                                "units": [w[v].attrs.get("units"), orig[v if v != "z" else "HGT_P0_L1_GST"].attrs.get("units")]}
orig_res["equivalent_values"] = bool(ok1)
res = {"against_original": orig_res,
       "provenance_notes": [n for n in f.provenance.notes if "vw_dir" in n or "lapse" in n]}

# (2) against the CF file CHM ran with
if args.reference:
    ref = Path(args.reference)
    res["against_chm_reference"] = {"reference": ref.name, "reference_md5": md5(ref),
                                    "expected_md5": "fa3ad8bca07ad1df7590556a3c0526b8 (SnowDA7 docs/FORZANTE.md)",
                                    **compare(str(path), str(ref))}
    ok2 = res["against_chm_reference"]["equivalent_for_chm_1_5_4"]
else:
    res["against_chm_reference"] = "not run: no --reference given; direct equivalence NOT established"
    ok2 = True
print(json.dumps(res, indent=1, default=str))
sys.exit(0 if ok1 and ok2 else 1)
