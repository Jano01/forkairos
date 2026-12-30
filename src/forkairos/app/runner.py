"""Run one download job of the app, in its own process::

    python -m forkairos.app.runner JOB_DIR

Reads ``JOB_DIR/job.json`` and ``JOB_DIR/basin.gpkg`` (written by
:func:`forkairos.app.core.new_job`), downloads with the chosen adapter, writes
``JOB_DIR/result.nc`` (+ ``.json`` provenance) and keeps ``JOB_DIR/status.json``
up to date. The log goes to ``JOB_DIR/log.txt``. If the job asks for a DEM, it is
downloaded first into ``JOB_DIR/dem/`` (seconds), so it is there even while a CDS
request waits in the queue.
"""
from __future__ import annotations

import json
import logging
import sys
import time
import traceback
from pathlib import Path

import geopandas as gpd

from forkairos.app.core import DEM_DIR, JOB_FILE, RESULT, write_state
from forkairos.domain import Domain


def run_dem(job_dir: Path, job: dict, domain: Domain, open_tile=None) -> Path:
    from forkairos import dem
    spec = job["dem"]
    out = job_dir / DEM_DIR / f"dem_{spec['product']}.tif"
    print(f"[forkairos] DEM {spec['product']} | {domain!r}", flush=True)
    r = dem.fetch(domain, spec["product"], out=out, resolution=spec.get("resolution"), open_tile=open_tile,
                  missing_tiles=spec.get("missing_tiles", "error"))
    print(f"[forkairos] written {out.name}: {r.resolution:g} m, {r.crs}, "
          f"{len(r.missing_tiles)} sea tiles, {r.empty_cells} empty cells", flush=True)
    write_state(job_dir, "running", dem_path=str(out))
    return out


def run(job_dir: Path, dem_opener=None) -> Path | None:
    job = json.loads((job_dir / JOB_FILE).read_text(encoding="utf-8"))
    domain = Domain(gdf=gpd.read_file(job_dir / "basin.gpkg"), buffer_km=job["buffer_km"], name=job["name"])
    if job.get("dem"):
        try:
            out = run_dem(job_dir, job, domain, dem_opener)
        except Exception as exc:
            if job["dem"].get("only"):
                raise
            traceback.print_exc()   # the forcing does not depend on the DEM: go on
            write_state(job_dir, "running", dem_error=f"{type(exc).__name__}: {exc}"[:500])
        if job["dem"].get("only"):
            return out
    levels = job.get("pressure_levels") or None
    print(f"[forkairos] {job['label']} | {domain!r} | {job['start']}..{job['end']} | {job['variables']}", flush=True)
    if job["kind"] == "era5_cds":
        from forkairos.adapters import era5
        f = era5.fetch(domain, job["start"], job["end"], job["variables"] or None,
                       cache_dir=job["cache"]["era5"], pressure_levels=levels)
    elif job["kind"] == "era5_arco":
        from forkairos.adapters import era5_arco
        cache = job["cache"].get("era5_arco") or str(Path(job["cache"]["era5"]).with_name(".cache_era5_arco"))
        f = era5_arco.fetch(domain, job["start"], job["end"], job["variables"] or None,
                            cache_dir=cache, pressure_levels=levels)
    elif job["kind"] == "ecmwf_open":
        from forkairos.adapters import ecmwf_open
        cache = job["cache"].get("ecmwf_open") or str(Path(job["cache"]["era5"]).with_name(".cache_ecmwf_open"))
        f = ecmwf_open.fetch(domain, job["start"], job["end"], job["variables"] or None,
                             cache_dir=cache, pressure_levels=levels, resolution=job["model"])
    elif job["kind"] == "open_meteo":
        from forkairos.adapters import open_meteo
        f = open_meteo.fetch(domain, job["start"], job["end"], job["model"], job["variables"] or None,
                             cache_dir=job["cache"]["open_meteo"], pressure_levels=levels)
    elif job["kind"] == "wrf_saag":
        from forkairos.adapters import wrf_saag
        f = wrf_saag.fetch(domain, job["start"], job["end"], job["variables"] or None,
                           cache_dir=job["cache"]["wrf_saag"], max_mb=job.get("max_mb", 2000.0),
                           workers=job.get("workers") or wrf_saag.DEFAULT_WORKERS,
                           negative_humidity=job.get("negative_humidity", "error"),
                           max_gap_h=int(job.get("max_gap_h", 3)))
    elif job["kind"] == "cr2met":
        from forkairos.adapters import cr2met       # a daily reference, written as it is (not the forcing format)
        ds, prov = cr2met.fetch(domain, job["start"], job["end"], job["model"], job["variables"] or None,
                                cache_dir=job["cache"]["cr2met"])
        out = cr2met.write(ds, job_dir / RESULT, prov)
        print(f"[forkairos] written {out.name}: {dict(ds.sizes)} ({prov.config['composition_by_month']})", flush=True)
        return out
    elif job["kind"] == "local":
        from forkairos.adapters import local
        f = local.fetch(job["local_path"], job["model"], domain, job["start"], job["end"],
                        job["variables"] or None)
    else:
        raise ValueError(f"Unknown provider kind {job['kind']!r}")
    from forkairos.io import write_intermediate
    out = write_intermediate(f.ds, job_dir / RESULT, f.provenance, humidity=job.get("humidity", "error"))
    print(f"[forkairos] written {out.name}: {dict(f.ds.sizes)}", flush=True)
    return out


def _exit_on_sigterm() -> None:
    """Slurm (time limit, scancel) and most schedulers stop a job with SIGTERM: turn it into an
    exit, so the job is recorded as failed and the cache locks are released (resume continues)."""
    import signal
    import threading
    if threading.current_thread() is threading.main_thread() and hasattr(signal, "SIGTERM"):
        def stop(signum, frame):
            raise SystemExit(143)
        signal.signal(signal.SIGTERM, stop)


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    job_dir = Path(argv[0])
    logging.basicConfig(level=logging.INFO, stream=sys.stdout, format="%(asctime)s %(levelname)s %(message)s")
    t0 = time.time()
    _exit_on_sigterm()
    write_state(job_dir, "running", started=time.strftime("%Y-%m-%d %H:%M:%S"))
    try:
        run(job_dir)
    except BaseException as exc:  # record every failure, also Ctrl-C
        traceback.print_exc()
        write_state(job_dir, "failed", error=f"{type(exc).__name__}: {exc}"[:2000],
                    seconds=round(time.time() - t0))
        return 1
    write_state(job_dir, "done", seconds=round(time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
