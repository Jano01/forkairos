"""Benchmark of WRF-SAAG downloads (case bench_wrf_download, verification/README.md).

    python bench_wrf_download.py run CACHE WORKERS DAY BASIN... [--json OUT]
    python bench_wrf_download.py reuse CACHE DAY BASIN... [--json OUT]
    python bench_wrf_download.py compare DIR... [--old OLD_DIR] [--json OUT]

``run``: one day of the CHM variables (tas, hurs, pr, uas, vas, rsds, rlds, ps) for the window
that contains every basin (:func:`forkairos.adapters.wrf_saag.prefetch`), into an empty CACHE
(``saag_latlon.nc`` may be copied in first, so that only the day is measured). Records wall
time, traffic, rate, requests and failed attempts, peak memory of the process, and the files
and bytes left in the cache. A basin argument ending in ``.gpkg`` is read with its 5 km margin;
``bbox:W,S,E,N`` is a box with no margin.

``reuse``: each basin alone from that cache, through :func:`forkairos.adapters.wrf_saag.fetch`
with a real HTTPS source: the traffic must be zero and every file cut from the larger window.

``compare``: the downloaded hourly files (not those cut from them by ``reuse``) that the caches
have in common must hold the same arrays (and the same bytes); ``--old`` compares them, cut to
its window, with a cache made earlier by another version.

A SIGTERM (``timeout``, ``scancel``) ends the process as an exception would: the locks of the
files in flight are released.
"""
import hashlib
import json
import resource
import signal
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr

from forkairos import Domain
from forkairos.adapters import wrf_saag as W

VARS = ["tas", "hurs", "pr", "uas", "vas", "rsds", "rlds", "ps"]


def domains(items):
    import geopandas as gpd
    out = []
    for b in items:
        if b.startswith("bbox:"):
            out.append(Domain.from_bbox(tuple(float(v) for v in b[5:].split(",")), name="bbox"))
        else:
            out.append(Domain(gdf=gpd.read_file(b), buffer_km=5.0, name=Path(b).stem))
    return out


def tree(path: Path) -> dict:
    files = [f for f in path.rglob("*") if f.is_file()]
    return {"files": len(files), "MB": round(sum(f.stat().st_size for f in files) / 2**20, 2),
            "leftover_lock_or_part": sorted(f.name for f in files if f.suffix in (".lock", ".part"))}


def peak_mb() -> float:
    """Peak resident memory of this process (Linux: ru_maxrss in KiB)."""
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)


def peak_children_mb() -> float:
    """Largest peak of the processes that ended (the metadata processes)."""
    return round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024, 1)


def run(cache, workers, day, items):
    cache = Path(cache)
    ds = domains(items)
    t0 = time.time()
    stats = W.prefetch(ds, day, day, VARS, cache, workers=int(workers), max_mb=1500)
    wall = time.time() - t0
    return {"workers": int(workers), "day": day, "wall_s": round(wall, 1),
            "MB_per_s_wall": round(stats.get("MB", 0) / wall, 2), "peak_memory_MB": peak_mb(),
            "peak_memory_metadata_process_MB": peak_children_mb(),
            "download": stats, "cache": tree(cache)}


def reuse(cache, day, items):
    out = []
    for d in domains(items):
        src = W.HttpSource(workers=2)
        t0 = time.time()
        f = W.fetch(d, day, day, VARS, cache, source=src, max_mb=0.0)        # max_mb=0: any download refused
        st = f.provenance.config["download"]
        out.append({"basin": d.name, "seconds": round(time.time() - t0, 1), "MB": round(src.bytes / 2**20, 3),
                    "requests": src.stats["requests"], "cut_from_cache": st["cut_from_cache"],
                    "cached": st["cached"], "sizes": dict(f.ds.sizes)})
    return {"reuse": out, "peak_memory_MB": peak_mb()}


def _arrays(f):
    with xr.open_dataset(f) as ds:
        return {v: ds[v].values for v in ds.data_vars}, json.loads(ds.attrs["window"])


def downloaded(d: Path) -> set:
    """Names of the hourly files of a cache that were downloaded, not cut from another one."""
    out = set()
    for p in d.glob("saag_20*.nc"):
        with xr.open_dataset(p) as ds:
            if "cut_from" not in ds.attrs:
                out.add(p.name)
    return out


def compare(dirs, old=None):
    dirs = [Path(d) for d in dirs]
    sets = [downloaded(d) for d in dirs]
    names = sorted(set.intersection(*sets))
    res = {"files": len(names), "same_names": all(s == sets[0] for s in sets[1:]),
           "files_per_dir": {d.name: len(s) for d, s in zip(dirs, sets)}}
    md5 = lambda f: hashlib.md5(f.read_bytes()).hexdigest()   # noqa: E731
    res["identical_bytes"] = all(md5(dirs[0] / n) == md5(d / n) for n in names for d in dirs[1:])
    same = True
    for n in names:
        a, _ = _arrays(dirs[0] / n)
        for d in dirs[1:]:
            b, _ = _arrays(d / n)
            same &= a.keys() == b.keys() and all(np.array_equal(a[k], b[k]) for k in a)
    res["identical_arrays"] = bool(same)
    if old:
        old = Path(old)
        checked, equal = 0, True
        for f in sorted(old.glob("saag_20*.nc")):
            stamp = f.name.split("_")[1]
            new = [dirs[0] / n for n in names if n.startswith(f"saag_{stamp}_")]
            if not new:
                continue
            o, (j0, j1, i0, i1) = _arrays(f)
            with xr.open_dataset(new[0]) as ds:
                cut = ds.sel(south_north=slice(j0, j1 - 1), west_east=slice(i0, i1 - 1))
                equal &= all(np.array_equal(o[k], cut[k].values) for k in o)
            checked += 1
        res["against_earlier_version"] = {"dir": old.name, "files": checked, "identical_arrays": bool(equal)}
    return res


if __name__ == "__main__":
    args = sys.argv[1:]
    out = None
    if "--json" in args:
        i = args.index("--json")
        out = args[i + 1]
        del args[i:i + 2]
    old = None
    if "--old" in args:
        i = args.index("--old")
        old = args[i + 1]
        del args[i:i + 2]
    def _term(signum, frame):
        raise SystemExit(143)
    signal.signal(signal.SIGTERM, _term)
    import logging
    logging.basicConfig(level=logging.INFO, stream=sys.stderr, format="%(asctime)s %(levelname)s %(message)s")
    cmd = args[0]
    if cmd == "run":
        res = run(args[1], args[2], args[3], args[4:])
    elif cmd == "reuse":
        res = reuse(args[1], args[2], args[3:])
    elif cmd == "compare":
        res = compare(args[1:], old)
    else:
        raise SystemExit(__doc__)
    print(json.dumps(res, indent=1, default=str))
    if out:
        Path(out).write_text(json.dumps(res, indent=1, default=str))
