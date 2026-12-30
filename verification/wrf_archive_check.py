"""Integrity and coverage of a WRF-SAAG archive in a forkairos cache (case wrf_archive, v0.3).

    python wrf_archive_check.py CACHE START END WINDOW [--basins ROOT] [--json OUT] [--manifest OUT]

``CACHE`` is the ``.cache_wrf_saag`` folder; ``WINDOW`` is ``j0,j1,i0,i1`` (the window that
``forkairos prefetch-wrf`` printed). Read only: nothing in the cache is changed.

For the window's files, every hour from ``START`` 00:00 to ``END`` + 1 day 00:00 (what
:func:`forkairos.adapters.wrf_saag.plan` asks for):

- the file is there, opens, and holds the raw WRF fields of the default variables, with the
  window's shape, its stamp, and finite values;
- values outside a plausible range (``RANGE``; for instance a negative ``Q2``) are counted
  with their hours and cells: they are the product's, not a fault of the copy;
- the accumulated radiation (``AC`` + ``I`` x 1e9 J m-2) does not decrease from hour to hour;
- no ``.lock`` or ``.part`` file is left;
- an MD5 of each file (``--manifest``), to check later copies or backups against.

With ``--basins ROOT`` (folders ``ROOT/*/trabajo/jobs/*/result.nc`` and the basin polygon in
``ROOT/*/cuenca/*.gpkg``): each result opens with its provenance, covers the period hour by
hour, has no missing values (``sfcWindDir`` is undefined in a calm: counted, not an error), and
its cells cover the polygon.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos.adapters import wrf_saag as W

RAW = sorted({f for v in W.DEFAULT for f in W.RAW[v]})
RANGE = {"T2": (180.0, 330.0), "PSFC": (3.0e4, 1.1e5), "Q2": (0.0, 0.05), "U10": (-80.0, 80.0),
         "V10": (-80.0, 80.0), "PREC_ACC_NC": (0.0, 300.0), "SNOW_ACC_NC": (0.0, 300.0)}


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def check_cache(cache: Path, start: str, end: str, window: tuple[int, int, int, int]):
    j0, j1, i0, i1 = window
    tag = f"{j0}_{j1}_{i0}_{i1}"
    stamps = pd.date_range(pd.Timestamp(start), pd.Timestamp(end) + pd.Timedelta("1D"), freq="1h")
    missing, bad, manifest, prev = [], [], {}, None
    outside = {}          # product values outside a plausible range: reported, not an integrity failure
    nbytes = 0
    for t in stamps:
        files = sorted(cache.glob(f"saag_{t:%Y%m%d%H}_{tag}_*.nc"))
        if not files:
            missing.append(str(t))
            prev = None
            continue
        f = files[0]
        nbytes += f.stat().st_size
        manifest[f.name] = md5(f)
        try:
            with xr.open_dataset(f) as ds:
                problems = [f"missing {n}" for n in RAW if n not in ds]
                problems += [f"{n} shape {ds[n].shape}" for n in RAW if n in ds and ds[n].shape != (j1 - j0, i1 - i0)]
                if pd.Timestamp(ds.attrs.get("stamp")) != t:
                    problems.append(f"stamp {ds.attrs.get('stamp')}")
                if "cut_from" in ds.attrs:
                    problems.append("cut from another file")
                for n in RAW:
                    if n not in ds:
                        continue
                    a = ds[n].values
                    if not np.isfinite(a).all():
                        problems.append(f"{n} not finite")
                    elif n in RANGE and not (RANGE[n][0] <= a.min() and a.max() <= RANGE[n][1]):
                        lo, hi = RANGE[n]
                        o = outside.setdefault(n, {"range": [lo, hi], "hours": 0, "values": 0, "min": float(a.min()),
                                                   "max": float(a.max()), "first": str(t), "cells": set()})
                        m = (a < lo) | (a > hi)
                        o["hours"] += 1
                        o["values"] += int(m.sum())
                        o["min"], o["max"], o["last"] = min(o["min"], float(a.min())), max(o["max"], float(a.max())), str(t)
                        o["cells"].update((int(j0 + j), int(i0 + i)) for j, i in zip(*np.nonzero(m)))
                acc = {k: ds[a].values.astype("f8") + ds[b].values.astype("f8") * 1e9
                       for k, (a, b) in W.ACCUMULATED_J.items() if a in ds and b in ds}
        except Exception as exc:                                     # noqa: BLE001
            bad.append({"file": f.name, "problems": [f"{type(exc).__name__}: {exc}"]})
            prev = None
            continue
        if prev is not None:
            for k, v in acc.items():
                if (v - prev[k] < -1.0).any():
                    problems.append(f"accumulated {k} decreases")
        prev = acc
        if problems:
            bad.append({"file": f.name, "problems": problems})
    static = sorted(cache.glob(f"saag_static_{tag}.nc"))
    leftovers = sorted(p.name for p in cache.iterdir() if p.suffix in (".lock", ".part"))
    every = [p for p in cache.iterdir() if p.is_file()]
    return {"window": list(window), "hours_expected": len(stamps), "hours_present": len(stamps) - len(missing),
            "missing": missing, "bad": bad,
            "outside_plausible_range": {n: {**o, "cells": len(o["cells"]), "cell_list": sorted(o["cells"])[:50]}
                                        for n, o in outside.items()},
            "static": [p.name for p in static], "leftover_lock_or_part": leftovers,
            "raw_fields": RAW, "window_files_MB": round(nbytes / 2**20, 1),
            "cache_files": len(every), "cache_MB": round(sum(p.stat().st_size for p in every) / 2**20, 1)}, manifest


def check_basin(folder: Path, start: str, end: str) -> dict:
    import geopandas as gpd
    from forkairos.app import core
    out = {"basin": folder.name}
    jobs = sorted((folder / "trabajo").glob("jobs/*/job.json"), key=lambda p: p.stat().st_mtime)
    if not jobs:
        out["error"] = "no job"
        return out
    state = core.read_job(jobs[-1].parent)
    if not state.get("result"):
        out["error"] = f"last job {jobs[-1].parent.name} {state.get('state')}: {state.get('error')}"
        return out
    res = jobs[-1].parent / "result.nc"
    ds, record = core.open_result(res, strict=True)
    t = pd.DatetimeIndex(ds["time"].values)
    want = pd.date_range(pd.Timestamp(start) + pd.Timedelta("1h"), pd.Timestamp(end) + pd.Timedelta("1D"), freq="1h")
    lat, lon = ds["lat"].values, ds["lon"].values
    poly = gpd.read_file(next((folder / "cuenca").glob("*.gpkg"))).to_crs(4326)
    w, s, e, n = poly.total_bounds
    dl = 0.5 * 4000 / 111000                                        # half a 4 km cell, in degrees (approximate)
    dl_lon = dl / np.cos(np.deg2rad(0.5 * (s + n)))
    dl = float(dl)
    out.update({
        "result": str(res.relative_to(folder)), "MB": round(res.stat().st_size / 2**20, 2),
        "first": str(t[0]), "last": str(t[-1]), "steps": len(t), "hours_missing": int(len(want.difference(t))),
        "regular_hourly": bool((np.diff(t.values).astype("timedelta64[m]") == np.timedelta64(60, "m")).all()),
        "cells": int(lat.size), "variables": sorted(ds.data_vars),
        "nan_fraction": {v: round(float(ds[v].isnull().mean()), 6) for v in ds.data_vars if "time" in ds[v].dims},
        "polygon_inside_cells": bool(lat.min() - dl <= s and n <= lat.max() + dl
                                     and lon.min() - dl_lon <= w and e <= lon.max() + dl_lon),
        "humidity": core.humidity_status(ds, record),
        "download": {k: record["config"].get("download", {}).get(k) for k in
                     ("files", "cached", "downloaded", "cut_from_cache", "MB", "requests")},
    })
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    opts = {}
    for k in ("--basins", "--json", "--manifest"):
        if k in args:
            i = args.index(k)
            opts[k] = args[i + 1]
            del args[i:i + 2]
    cache, start, end, win = Path(args[0]), args[1], args[2], tuple(int(v) for v in args[3].split(","))
    res, manifest = check_cache(cache, start, end, win)
    res["period"] = [start, end]
    if "--basins" in opts:
        res["basins"] = [check_basin(d, start, end) for d in sorted(Path(opts["--basins"]).iterdir())
                         if (d / "cuenca").is_dir()]
    res["ok"] = (not res["missing"] and not res["bad"] and not res["leftover_lock_or_part"]
                 and all("error" not in b and b["hours_missing"] == 0 and b["polygon_inside_cells"]
                         and not any(f > 0 for v, f in b["nan_fraction"].items() if v != "sfcWindDir")
                         for b in res.get("basins", [])))
    text = json.dumps(res, indent=1, default=str)
    print(text)
    if "--json" in opts:
        Path(opts["--json"]).write_text(text)
    if "--manifest" in opts:
        Path(opts["--manifest"]).write_text("".join(f"{h}  {n}\n" for n, h in sorted(manifest.items())))
