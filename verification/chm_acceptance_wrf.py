"""Case chm_acceptance_wrf (verification/README.md): a CHM forcing prepared from WRF-SAAG with
the operational path of forkairos v0.3 only, the one the app runs, for CHM 1.5.4 on the El Yeso
mesh.

    python verification/chm_acceptance_wrf.py WORK [START=2020-06-17 END=2020-06-19] [--compare OLD.nc]

1. A download job of the app (forkairos.app.core.new_job + runner.main) with the default humidity
   policy "error": WRF-SAAG's supersaturated Q2 makes it stop, and the message is recorded.
2. The same job with the humidity policy "clip": the result keeps the product's values.
3. forkairos.app.core.export_chm: resampled to 0.04 degree (precipitation by the exact overlap),
   constant lapse rate 0.0065 K/m (WRF-SAAG has no pressure levels here), humidity "clip",
   undefined directions "persist".

The box covers the CHM mesh (EY_16dir_T15_V2_perm_mesh, -33.97..-33.22, -70.38..-69.72) with
margin. Network: data.gdex.ucar.edu, about 0.44 GB per day (whole chunks), unless the cache
WORK/.cache_wrf_saag already holds the files. ``--compare`` gives the largest difference with an
earlier forcing of the same period. The run checks the format and the operational path, not the
quality of WRF-SAAG.
"""
import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

from forkairos.app import core, runner
from forkairos.provenance import md5

args = sys.argv[1:]
compare = None
if "--compare" in args:
    i = args.index("--compare")
    compare = Path(args[i + 1])
    del args[i:i + 2]
WORK = Path(args[0]).resolve()
START = args[1] if len(args) > 1 else "2020-06-17"
END = args[2] if len(args) > 2 else "2020-06-19"
BBOX = (-70.45, -34.05, -69.65, -33.15)
WANT = ["tas", "hurs", "pr", "uas", "vas", "rsds", "rlds", "ps"]
WORK.mkdir(parents=True, exist_ok=True)

basin = core.basin_from_bbox(BBOX)
P = core.providers()["wrf_saag"]
res = {"period": [START, END], "bbox": list(BBOX), "path": "forkairos.app.core.new_job + runner.main, "
       "then forkairos.app.core.export_chm (no other step)"}

job_e = core.new_job(WORK / "error", P, basin, "EY_mesh", 0.0, START, END, WANT, cache_root=WORK, max_mb=1500)
code = runner.main([str(job_e)])
res["policy_error"] = {"exit": code, "state": core.read_job(job_e)["state"],
                       "error": core.read_job(job_e).get("error", "")[-400:]}

job = core.new_job(WORK / "clip", P, basin, "EY_mesh", 0.0, START, END, WANT, cache_root=WORK, max_mb=1500,
                   humidity="clip")
if runner.main([str(job)]) != 0:
    print(core.read_job(job).get("error"))
    sys.exit(1)
result = Path(core.read_job(job)["result"])
ds, record = core.open_result(result, strict=True)
hum = core.humidity_status(ds, record)
res["result"] = {"sizes": dict(ds.sizes), "humidity": hum, "md5": md5(result),
                 "download": record["config"].get("download")}
before = md5(result)

out, notes = core.export_chm(result, "constant", 0.0065, out_dir=WORK / "chm", grid=0.04, humidity="clip",
                             undefined_direction="persist")
rec = json.loads(out.with_name(out.name + ".json").read_text(encoding="utf-8"))
w = xr.open_dataset(out)
lat, lon = w["latitude"].values, w["longitude"].values
res["forcing"] = {
    "result_unchanged": md5(result) == before,
    "humidity_policy": rec["config"]["humidity_policy"],
    "notes": [n for n in notes if "Humidity policy" in n or "undefined" in n or "Resampled" in n],
    "chm_sizes": dict(w.sizes), "lat_range": [float(lat.min()), float(lat.max())],
    "lon_range": [float(lon.min()), float(lon.max())],
    "covers_mesh": bool(lat.min() < -33.97 and lat.max() > -33.22 and lon.min() < -70.38 and lon.max() > -69.72),
    "time": [str(w.time.values[0])[:16], str(w.time.values[-1])[:16], int(w.sizes["time"])],
    "variables": {v: {"units": w[v].attrs.get("units"), "min": float(np.nanmin(w[v])), "max": float(np.nanmax(w[v])),
                      "nan": int(np.isnan(w[v].values).sum())} for v in sorted(w.data_vars)},
    "md5": md5(out), "size_MB": round(out.stat().st_size / 1e6, 2)}
if compare is not None:
    with xr.open_dataset(compare) as o:
        same = set(o.data_vars) == set(w.data_vars) and dict(o.sizes) == dict(w.sizes)
        res["compare_with_earlier"] = {
            "file": compare.name, "same_variables_and_sizes": same,
            "max_abs_diff": {v: float(np.abs(w[v].values - o[v].values).max()) for v in w.data_vars} if same else None,
            "same_times": bool(same and (o.time.values == w.time.values).all())}
w.close()
(WORK / "chm_acceptance_wrf.json").write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
print(json.dumps(res, indent=1, default=str))
ok = (res["policy_error"]["exit"] == 1 and res["forcing"]["covers_mesh"] and res["forcing"]["result_unchanged"]
      and not any(v["nan"] for v in res["forcing"]["variables"].values())
      and res["forcing"]["variables"]["rh"]["max"] <= 100.0)
sys.exit(0 if ok else 1)
