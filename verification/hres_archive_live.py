"""Case hres_archive_live (verification/README.md): one controlled run of the HRES archive.

    python verification/hres_archive_live.py OUT_DIR [RUN=2026-12-28T00] > hres_archive_live.json

Network: the ECMWF open-data mirrors (Google Cloud, then AWS). Volume: one run at 0.25
degree, steps 0-12 h (5 lead times x 8 fields, byte ranges of ~0.3 MB each: ~12 MB). Nothing
is scheduled: the archive is updated once, then the same update is repeated to show it
downloads nothing more.

Checks: the estimate; archive, manifest and checksums; the forecast kept as published
(accumulations from the run start, GRIB units); a second update that only finds the run
complete; ``verify``; the status of the following day (missing runs listed).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import hres_archive as H
from forkairos.adapters import ecmwf_open as eo

OUT = Path(sys.argv[1])
RUN = pd.Timestamp(sys.argv[2] if len(sys.argv) > 2 else "2026-12-28T00")
cfg = H.Config(name="elyeso", bbox=[-70.25, -33.75, -69.85, -33.45], root=str(OUT / "archive"),
               resolution="0p25", runs=[RUN.hour], max_step=12, variables=list(eo.DEFAULT), first_day=str(RUN.date()))
cfg.check()


class Counting:
    def __init__(self):
        self.get, self.calls, self.bytes = eo.http_getter(), 0, 0

    def __call__(self, path, byte_range=None):
        b = self.get(path, byte_range)
        self.calls += 1
        self.bytes += len(b)
        return b


res = {"run": str(RUN), "config": {k: v for k, v in vars(cfg).items() if k != "root"},
       "estimate_1_run": H.estimate(cfg, 1),
       "estimate_elyeso_0p1_144h_2runs_365d": H.estimate(H.Config(name="e", bbox=cfg.bbox, root=".", resolution="0p1",
                                                               max_step=144, variables=list(eo.DEFAULT)), 365),
       "estimate_elyeso_0p1_360h_2runs_365d": H.estimate(H.Config(name="e", bbox=cfg.bbox, root=".", resolution="0p1",
                                                               max_step=360, variables=list(eo.DEFAULT)), 365)}
g = Counting()
now = RUN + pd.Timedelta("20h")
first = H.update(cfg, str(RUN.date()), str(RUN.date()), getter=g, now=now)
res["first_update"] = {**first, "requests": g.calls, "MB": round(g.bytes / 2**20, 2)}
d = H.run_dir(cfg, RUN)
ds = xr.open_dataset(d / "run.nc")
man = json.loads((d / "manifest.json").read_text())
res["archived_run"] = {"variables": {v: ds[v].attrs.get("units") for v in ds.data_vars},
                       "steps_h": (ds.step.values / np.timedelta64(1, "h")).tolist(),
                       "valid_time_last": str(ds.valid_time.values[-1])[:16],
                       "cells": [ds.sizes["lat"], ds.sizes["lon"]],
                       "tp_box_mean_m_by_step": [round(float(v), 6) for v in ds["tp"].mean(["lat", "lon"]).values],
                       "tp_nondecreasing": bool((np.diff(ds["tp"].values, axis=0) >= -1e-9).all()),
                       "run_nc_kB": round((d / "run.nc").stat().st_size / 1024, 1),
                       "manifest_messages": sum(len(r["messages"]) for r in man["records"]),
                       "manifest_grib_path_0": man["records"][0]["grib_path"]}
g2 = Counting()
second = H.update(cfg, str(RUN.date()), str(RUN.date()), getter=g2, now=now)
res["second_update"] = {**second, "requests": g2.calls}
res["verify"] = H.verify(cfg)
res["status_next_day"] = H.status(cfg, str(RUN.date()), str((RUN + pd.Timedelta("1D")).date()),
                                  now=RUN + pd.Timedelta("1D") + pd.Timedelta("20h"))
print(json.dumps(res, indent=1, default=str))
