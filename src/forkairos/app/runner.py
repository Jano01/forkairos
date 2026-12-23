"""Run one download job of the app, in its own process::

    python -m forkairos.app.runner JOB_DIR

Reads ``JOB_DIR/job.json`` and ``JOB_DIR/basin.gpkg`` (written by
:func:`forkairos.app.core.new_job`), downloads with the chosen adapter, writes
``JOB_DIR/result.nc`` (+ ``.json`` provenance) and keeps ``JOB_DIR/status.json``
up to date. The log goes to ``JOB_DIR/log.txt``.
"""
from __future__ import annotations

import json
import logging
import sys
import time
import traceback
from pathlib import Path

import geopandas as gpd

from forkairos.app.core import JOB_FILE, RESULT, write_state
from forkairos.domain import Domain


def run(job_dir: Path) -> Path:
    job = json.loads((job_dir / JOB_FILE).read_text(encoding="utf-8"))
    domain = Domain(gdf=gpd.read_file(job_dir / "basin.gpkg"), buffer_km=job["buffer_km"], name=job["name"])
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
    elif job["kind"] == "open_meteo":
        from forkairos.adapters import open_meteo
        f = open_meteo.fetch(domain, job["start"], job["end"], job["model"], job["variables"] or None,
                             cache_dir=job["cache"]["open_meteo"], pressure_levels=levels)
    elif job["kind"] == "local":
        from forkairos.adapters import local
        f = local.fetch(job["local_path"], job["model"], domain, job["start"], job["end"],
                        job["variables"] or None)
    else:
        raise ValueError(f"Unknown provider kind {job['kind']!r}")
    from forkairos.io import write_intermediate
    out = write_intermediate(f.ds, job_dir / RESULT, f.provenance)
    print(f"[forkairos] written {out.name}: {dict(f.ds.sizes)}", flush=True)
    return out


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    job_dir = Path(argv[0])
    logging.basicConfig(level=logging.INFO, stream=sys.stdout, format="%(asctime)s %(levelname)s %(message)s")
    t0 = time.time()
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
