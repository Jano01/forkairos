"""A plain archive of ECMWF IFS HRES forecasts from ECMWF Open Data, for chosen boxes.

The open-data mirrors keep past runs today (Google Cloud from 2023-07-12 on 29-dic-2026), but
their retention is not guaranteed; data.ecmwf.int keeps about three days. This module keeps,
for each configured box, every run with all its lead times, **as forecasts**: nothing is
de-accumulated, joined or converted, and the archive is not the forcing format (an hourly
series is made from it by :mod:`forkairos.adapters.ecmwf_open`, not here).

Layout of an archive (``root``)::

    root/<name>/<res>/<YYYYMMDD>/<HH>z/run.nc          one run, dims (step, lat, lon)
    root/<name>/<res>/<YYYYMMDD>/<HH>z/manifest.json   written last: a run without it is incomplete
    root/<name>/<res>/<YYYYMMDD>/<HH>z/partial/         steps of an interrupted run (resumed)
    root/<name>/archive.json                            the configuration the archive was made with

In ``run.nc`` each variable keeps its GRIB short name and units (``tp`` in m accumulated from
the run start, ``ssrd`` in J m-2 accumulated, ...), with coordinates ``init_time`` (scalar),
``step`` (lead time) and ``valid_time`` (init + step). The manifest records each GRIB message used
(its index entry: date, time, step, param, levtype, offset and length), the MD5 of its bytes,
the mirror path and the SHA-256 of ``run.nc``.

No service, database or server: one command, safe to run again (runs already archived are
skipped, interrupted ones resumed, two at once refused by a lock file), for cron or the
Windows Task Scheduler::

    python -m forkairos.hres_archive estimate config.yaml --days 365
    python -m forkairos.hres_archive status   config.yaml --start 2026-12-01
    python -m forkairos.hres_archive update   config.yaml --start 2026-12-20 [--max-runs 4] [--dry-run]
    python -m forkairos.hres_archive verify   config.yaml

Nothing here schedules itself: periodic runs exist only if someone registers the command.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos.adapters import ecmwf_open as eo
from forkairos.io import atomic_target

FORMAT = "forkairos-hres-archive-1"
# Lead times published for the 00 and 12 UTC runs (ECMWF open data documentation, checked
# on the mirror 29-dic-2026, 0p25 and 0p1): 0-144 h every 3 h, 150-360 h every 6 h. Runs 06/18: 0-144 h every 3 h.
STEPS_00_12 = tuple(range(0, 145, 3)) + tuple(range(150, 361, 6))
STEPS_06_18 = tuple(range(0, 145, 3))
# GRIB short name, expected units; the archive stores what the GRIB says, nothing converted.
FIELDS = {k: (v[0], v[1]) for k, v in eo.VARIABLES.items()}
LATENCY_H = 8          # a run is looked for this many hours after its start time
# Measured 29-dic-2026 on the 00z run of 2026-12-28, 8 surface fields, El Yeso: transfer per field
# (byte range of the global GRIB message plus the index files) 0.42-0.45 MB at 0p25 and 1.95 MB at
# 0p1; run.nc of a small box ~43 kB, almost all of it NetCDF/HDF5 structure.
RUN_OVERHEAD_KB = 45
MB_FIELD_MEASURED = {"0p25": 0.45, "0p1": 1.95}
GLOBAL_CELLS = {"0p25": 1440 * 721, "0p1": 3600 * 1801}


@dataclass
class Config:
    name: str
    bbox: list[float]                      # [W, S, E, N] in degrees
    root: str
    resolution: str = "0p25"
    runs: list[int] = field(default_factory=lambda: [0, 12])
    max_step: int = 144
    variables: list[str] = field(default_factory=lambda: list(eo.DEFAULT))
    first_day: str | None = None           # the archive is not wanted before this day

    @classmethod
    def load(cls, path: str | Path) -> "Config":
        import yaml
        cfg = cls(**yaml.safe_load(Path(path).read_text(encoding="utf-8")))
        cfg.check()
        return cfg

    def check(self) -> None:
        if self.resolution not in eo.RESOLUTIONS:
            raise ValueError(f"resolution must be one of {list(eo.RESOLUTIONS)}")
        if not set(self.runs) <= {0, 6, 12, 18}:
            raise ValueError("runs must be among 0, 6, 12, 18")
        bad = [v for v in self.variables if v not in FIELDS]
        if bad:
            raise KeyError(f"Unknown variables {bad}; known: {sorted(FIELDS)}")
        w, s, e, n = self.bbox
        if not (-180 <= w < e <= 180 and -90 <= s < n <= 90):
            raise ValueError(f"bbox must be [W, S, E, N] in degrees, got {self.bbox}")
        if not self.name.replace("_", "").replace("-", "").isalnum():
            raise ValueError("name: letters, digits, '-' and '_' only")

    def steps(self, hour: int) -> list[int]:
        allowed = STEPS_00_12 if hour in (0, 12) else STEPS_06_18
        return [s for s in allowed if s <= self.max_step]

    def area(self) -> list[float]:
        step = eo.RESOLUTIONS[self.resolution]
        w, s, e, n = self.bbox
        import math
        q = lambda v, f: round(f(round(v / step, 6)) * step, 6)   # noqa: E731
        return [q(n, math.ceil), q(w, math.floor), q(s, math.floor), q(e, math.ceil)]


def run_dir(cfg: Config, run: pd.Timestamp) -> Path:
    return Path(cfg.root) / cfg.name / cfg.resolution / run.strftime("%Y%m%d") / f"{run.hour:02d}z"


def expected_runs(cfg: Config, start: str, end: str | None = None,
                  now: pd.Timestamp | None = None) -> list[pd.Timestamp]:
    """Runs from ``start`` to ``end`` (default: the last one published, ``LATENCY_H`` ago)."""
    now = now or pd.Timestamp.now("UTC").tz_localize(None)
    last = now - pd.Timedelta(hours=LATENCY_H)
    end_t = min(pd.Timestamp(end) + pd.Timedelta(hours=23), last) if end else last
    first = max(pd.Timestamp(start), pd.Timestamp(eo.FIRST_DAY[cfg.resolution]),
                pd.Timestamp(cfg.first_day) if cfg.first_day else pd.Timestamp(start))
    hours = pd.date_range(first.normalize(), end_t, freq="6h")
    return [t for t in hours if t.hour in cfg.runs and t >= first]


# --------------------------------------------------------------------------- state

def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def state(cfg: Config, run: pd.Timestamp) -> str:
    """``complete`` (manifest present and checksum right when ``verify``), ``partial`` or ``missing``."""
    d = run_dir(cfg, run)
    if (d / "manifest.json").exists() and (d / "run.nc").exists():
        return "complete"
    if (d / "partial").exists() and any((d / "partial").iterdir()):
        return "partial"
    return "missing"


def status(cfg: Config, start: str, end: str | None = None, now=None) -> dict:
    runs = expected_runs(cfg, start, end, now)
    out: dict[str, list[str]] = {"complete": [], "partial": [], "missing": []}
    for r in runs:
        out[state(cfg, r)].append(r.strftime("%Y-%m-%d %Hz"))
    return {"expected": len(runs), **{k: v for k, v in out.items()}}


def verify(cfg: Config) -> list[str]:
    """Problems of the archived runs: a checksum that does not match, a run file without manifest."""
    problems = []
    base = Path(cfg.root) / cfg.name / cfg.resolution
    for m in sorted(base.glob("*/*z/manifest.json")):
        rec = json.loads(m.read_text(encoding="utf-8"))
        f = m.parent / "run.nc"
        if not f.exists():
            problems.append(f"{m.parent}: manifest without run.nc")
        elif _sha256(f) != rec["run_sha256"]:
            problems.append(f"{m.parent}: run.nc does not match its manifest")
    for f in sorted(base.glob("*/*z/run.nc")):
        if not (f.parent / "manifest.json").exists():
            problems.append(f"{f.parent}: run.nc without manifest (incomplete write)")
    return problems


# --------------------------------------------------------------------------- estimate

def estimate(cfg: Config, days: int = 365) -> dict:
    """What ``days`` of archive cost: transfer, and storage before and after the spatial cut.

    - ``download_MB_per_run``: the byte ranges of one run (measured MB per field, index included);
    - ``storage_before_crop_GB``: the downloaded GRIB messages kept whole (global fields as
      published: about the transfer); ``global_float32_GB``: the same fields decoded, uncompressed;
    - ``storage_after_crop_MB``: what the archive keeps (float32 values of the box before NetCDF
      compression, plus ~45 kB of file structure per run): an upper bound."""
    step = eo.RESOLUTIONS[cfg.resolution]
    n, w, s, e = cfg.area()
    cells = (round((n - s) / step) + 1) * (round((e - w) / step) + 1)
    per_run = {h: len(cfg.steps(h)) for h in cfg.runs}
    nvar = len(cfg.variables)
    fields = sum(per_run.values()) * nvar * days
    runs = len(cfg.runs) * days
    mb_field = MB_FIELD_MEASURED.get(cfg.resolution, eo.MB_FIELD[cfg.resolution]["sfc"])
    store = fields * cells * 4 / 2**20 + runs * RUN_OVERHEAD_KB / 1024
    traffic = fields * mb_field
    return {"resolution": cfg.resolution, "cells": cells, "runs": sorted(cfg.runs), "runs_per_day": len(cfg.runs),
            "max_step_h": cfg.max_step, "steps_per_run": per_run, "variables": list(cfg.variables), "days": days,
            "fields": fields, "download_MB_per_run": {h: round(k * nvar * mb_field, 1) for h, k in per_run.items()},
            "traffic_GB": round(traffic / 1024, 1),
            "storage_before_crop_GB": round(traffic / 1024, 1),
            "global_float32_GB": round(fields * GLOBAL_CELLS[cfg.resolution] * 4 / 2**30, 1),
            "storage_after_crop_MB": round(store, 1), "storage_MB_upper": round(store, 1),
            "note": "transfer: each field is a byte range of the global GRIB file plus its index (measured MB per "
                    "field), so it does not shrink with the box; storage after the cut: float32 values of the box "
                    "before compression plus ~45 kB of file structure per run (an upper bound)"}


# --------------------------------------------------------------------------- download

def _part(cfg: Config, run: pd.Timestamp, st: int) -> Path:
    return run_dir(cfg, run) / "partial" / f"step_{st:03d}.nc"


def _fetch_step(cfg: Config, run: pd.Timestamp, st: int, getter, rows, cols) -> xr.Dataset:
    """One lead time of a run, read and checked (in a worker thread: no file is written here,
    HDF5 is not safe across threads)."""
    path, index = eo.read_index(getter, run, st, cfg.resolution, "sfc")
    want = {FIELDS[v][0]: v for v in cfg.variables}
    entries = [e for e in index if e["param"] in want and e.get("levtype") == "sfc" and not e.get("levelist")]
    found = {e["param"] for e in entries}
    if set(want) - found:
        raise KeyError(f"{path} lacks {sorted(set(want) - found)}")
    ds = xr.Dataset()
    messages = []
    for group in eo._ranges(entries):
        a = group[0]["_offset"]
        raw = getter(path, (a, group[-1]["_offset"] + group[-1]["_length"] - 1))
        for e in group:
            msg = raw[e["_offset"] - a:e["_offset"] - a + e["_length"]]
            if len(msg) != e["_length"]:
                raise IOError(f"{path}: short read for {e['param']}")
            keys, values = eo.decode(msg, rows, cols)
            short = e["param"]
            units = FIELDS[want[short]][1]
            if eo._units(keys["units"]) != units:
                raise ValueError(f"{short} in {path} has units {keys['units']!r}, expected {units!r}")
            if str(e.get("date")) != run.strftime("%Y%m%d") or int(str(e.get("time", "0"))[:2] or 0) != run.hour \
                    or str(e.get("step")) not in (str(st), f"0-{st}"):
                raise ValueError(f"{path}: index entry {e} is not run {run} step {st}")
            ds[short] = (("lat", "lon"), values.astype("float32"),
                         {"units": keys["units"], "grib_shortName": short, "forkairos_name": want[short]})
            messages.append({**{k: e.get(k) for k in ("date", "time", "step", "param", "levtype", "_offset",
                                                    "_length")}, "md5": hashlib.md5(msg).hexdigest()})
    ds.attrs = {"grib_path": path, "messages": json.dumps(messages)}
    return ds


def archive_run(cfg: Config, run: pd.Timestamp, getter=None, workers: int = 4) -> dict:
    """Archive one run (resuming its partial steps). Returns its manifest."""
    d = run_dir(cfg, run)
    if state(cfg, run) == "complete":
        return json.loads((d / "manifest.json").read_text(encoding="utf-8"))
    getter = getter or eo.http_getter()
    rows, cols, lat, lon = eo.box_index(cfg.area(), eo.RESOLUTIONS[cfg.resolution])
    steps = cfg.steps(run.hour)
    parts = [_part(cfg, run, st) for st in steps]
    todo = [st for st, p in zip(steps, parts) if not p.exists()]
    errors = []
    with ThreadPoolExecutor(workers) as pool:
        futures = {pool.submit(_fetch_step, cfg, run, st, getter, rows, cols): st for st in todo}
        for fut in as_completed(futures):           # each step is kept as soon as it arrives
            try:
                ds = fut.result()
            except Exception as exc:
                errors.append(exc)
                continue
            part = _part(cfg, run, futures[fut])
            part.parent.mkdir(parents=True, exist_ok=True)
            with atomic_target(part) as tmp:
                ds.to_netcdf(tmp)
    if errors:
        raise errors[0]
    fields, records = {}, []
    for st, p in zip(steps, parts):
        with xr.open_dataset(p) as ds:
            for v in ds.data_vars:
                fields.setdefault(v, []).append(ds[v].load())
            records.append({"step": st, "grib_path": ds.attrs["grib_path"],
                            "messages": json.loads(ds.attrs["messages"])})
    out = xr.Dataset({v: xr.concat(a, dim="step") for v, a in fields.items()},
                     coords={"step": ("step", pd.to_timedelta(steps, "h"), {"long_name": "lead time"}),
                             "lat": lat, "lon": lon})
    out = out.assign_coords(init_time=run, valid_time=("step", run + pd.to_timedelta(steps, "h")))
    out.attrs = {"format": FORMAT, "product": eo.PRODUCT, "archive": cfg.name, "resolution": cfg.resolution,
                 "init_time": str(run), "content": "forecast fields as published: GRIB names and units, "
                 "accumulated fields from the run start; not a reconstructed series"}
    enc = {v: {"zlib": True, "complevel": 4} for v in out.data_vars}
    with atomic_target(d / "run.nc") as tmp:
        out.to_netcdf(tmp, encoding=enc)
    manifest = {"format": FORMAT, "init_time": str(run), "resolution": cfg.resolution,
                "area_NWSE": cfg.area(), "variables": {v: FIELDS[v] for v in cfg.variables},
                "steps": steps, "mirrors": list(eo.MIRRORS), "records": records,
                "run_sha256": _sha256(d / "run.nc"), "written": pd.Timestamp.now("UTC").isoformat()}
    with atomic_target(d / "manifest.json") as tmp:
        Path(tmp).write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    for p in parts:
        p.unlink()
    (d / "partial").rmdir()
    return manifest


class Locked(RuntimeError):
    pass


def _lock(cfg: Config):
    p = Path(cfg.root) / cfg.name / ".lock"
    p.parent.mkdir(parents=True, exist_ok=True)
    try:
        fd = os.open(p, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        raise Locked(f"{p} exists: another update is running (remove it if none is)") from None
    os.write(fd, str(os.getpid()).encode())
    os.close(fd)
    return p


def update(cfg: Config, start: str, end: str | None = None, max_runs: int | None = None,
           getter=None, dry_run: bool = False, now=None) -> dict:
    """Archive the runs of ``start``..``end`` not yet complete, oldest first. A run absent from
    the mirrors is reported, not retried for ever: it stays ``missing`` for the next call."""
    todo = [r for r in expected_runs(cfg, start, end, now) if state(cfg, r) != "complete"]
    if max_runs is not None:
        todo = todo[:max_runs]
    report = {"todo": [r.strftime("%Y-%m-%d %Hz") for r in todo], "archived": [], "failed": {}}
    if dry_run or not todo:
        return report
    lock = _lock(cfg)
    try:
        meta = Path(cfg.root) / cfg.name / "archive.json"
        if not meta.exists():
            with atomic_target(meta) as tmp:
                Path(tmp).write_text(json.dumps({"format": FORMAT, **asdict(cfg)}, indent=1), encoding="utf-8")
        getter = getter or eo.http_getter()
        for r in todo:
            try:
                archive_run(cfg, r, getter)
                report["archived"].append(r.strftime("%Y-%m-%d %Hz"))
            except (FileNotFoundError, KeyError, ValueError, IOError, RuntimeError) as exc:
                report["failed"][r.strftime("%Y-%m-%d %Hz")] = f"{type(exc).__name__}: {exc}"
    finally:
        lock.unlink(missing_ok=True)
    return report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m forkairos.hres_archive", description=__doc__.split("\n")[0])
    ap.add_argument("command", choices=["estimate", "status", "update", "verify"])
    ap.add_argument("config")
    ap.add_argument("--start")
    ap.add_argument("--end")
    ap.add_argument("--days", type=int, default=365)
    ap.add_argument("--max-runs", type=int)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)
    cfg = Config.load(a.config)
    if a.command == "estimate":
        out = estimate(cfg, a.days)
    elif a.command == "verify":
        out = {"problems": verify(cfg)}
    else:
        if not a.start:
            ap.error("--start is required")
        out = status(cfg, a.start, a.end) if a.command == "status" else \
            update(cfg, a.start, a.end, a.max_runs, dry_run=a.dry_run)
    print(json.dumps(out, indent=1))
    return 1 if (a.command == "verify" and out["problems"]) or (a.command == "update" and out.get("failed")) else 0


if __name__ == "__main__":
    sys.exit(main())
