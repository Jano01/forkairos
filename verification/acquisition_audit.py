"""Case acquisition_audit (verification/README.md): what each provider returned, checked the same way.

    python verification/acquisition_audit.py WORK_DIR CASES.json > acquisition_audit.json

Offline: it reads only caches that the live checks already filled (arco_live, cds_live,
om_precipitation, om_conventions). The network is blocked: a second fetch must come whole from the
cache. CASES.json lists them (paths stay out of the repository; see local_data.example.json):

    {"arco": {"cache": ".../arco_live/cache", "start": "2020-07-03", "end": "2020-07-03",
              "bbox": [410000, 6281000, 420000, 6291000], "crs": "EPSG:32719", "variables": ["tas", "pr"]},
     "cds": {...}, "open_meteo:toro": {"basin": ".../basin.gpkg", "buffer_km": 5, ..., "model": "era5"}}

The part of a key before ":" names the provider.

For each case, in order:
1. requested against received: variables, period and the bounding box;
2. temporal coverage: every stamp from start 01:00 to end+1 00:00, hourly, none repeated;
3. spatial coverage: the grid cells, with half a spacing, contain the requested box;
4. units: the canonical units of forkairos.vocabulary (schema.validate);
5. accumulated variables (pr, prsn, rsds, rlds): non-negative; the provider's convention is
   quoted from adapters.base.CONVENTIONS with its own mark, nothing more is declared here;
6. missing data: NaN fraction per variable;
7. cache reuse: the same fetch with the network blocked gives identical values;
8. provenance and the intermediate format: written, the record matches (provenance.check, full),
   reopened by io.open_intermediate, values equal to float32 precision.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from forkairos import Domain, io, provenance, schema
from forkairos.adapters import base, era5, era5_arco
from forkairos.adapters import open_meteo as om

ACCUMULATED = ("pr", "prsn", "rsds", "rlds")


class Blocked(RuntimeError):
    pass


def _no_network(*a, **k):
    raise Blocked("network blocked: the cache should have answered")


class _NoSession:
    def get(self, *a, **k):
        _no_network()


class _NoClient:
    def retrieve(self, *a, **k):
        _no_network()


def fetch(provider, c, offline):
    dom = (Domain(c["basin"], buffer_km=c.get("buffer_km", 10.0)) if "basin" in c else
           Domain.from_bbox(tuple(c["bbox"]), crs=c.get("crs", "EPSG:4326"), name="audit"))
    args = (dom, c["start"], c["end"])
    if provider == "arco":
        return dom, era5_arco.fetch(*args, variables=c["variables"], cache_dir=c["cache"],
                                    getter=_no_network if offline else None)
    if provider == "cds":
        return dom, era5.fetch(*args, variables=c["variables"], cache_dir=c["cache"],
                               client=_NoClient() if offline else None)
    if provider == "open_meteo":
        return dom, om.fetch(*args, c.get("model", "era5"), variables=c["variables"], cache_dir=c["cache"],
                             session=_NoSession() if offline else None)
    raise ValueError(provider)


def audit(provider, c, work):
    out, ok = {}, {}
    try:
        dom, f = fetch(provider, c, offline=True)            # 7. the cache alone must answer
    except Blocked as e:
        return {"ok": False, "error": f"cache incomplete: {e}"}
    ds = f.ds
    # 1. requested vs received
    want = set(c["variables"])
    got = set(ds.data_vars) - set(schema.CF_AUX)
    out["variables"] = {"requested": sorted(want), "missing": sorted(want - got),
                        "also_received": sorted(got - want)}
    ok["requested variables received"] = not (want - got)
    # 2. time
    t = pd.DatetimeIndex(ds.time.values)
    expect = pd.date_range(pd.Timestamp(c["start"]) + pd.Timedelta("1h"),
                           pd.Timestamp(c["end"]) + pd.Timedelta("1D"), freq="h")
    out["time"] = {"first": str(t[0]), "last": str(t[-1]), "n": len(t), "expected_n": len(expect),
                   "coverage_attrs": [ds.attrs.get(k) for k in schema.COVERAGE_ATTRS]}
    ok["every stamp of the period, hourly, end-labelled"] = bool(len(t) == len(expect) and (t == expect).all())
    # 3. space
    w, s, e, n = dom.bbox
    hl, hn = (float(np.abs(np.diff(ds[k].values)).min()) / 2 if ds.sizes[k] > 1 else 0.0 for k in ("lat", "lon"))
    lat, lon = ds.lat.values, ds.lon.values
    out["space"] = {"requested_bbox_deg": [round(v, 4) for v in (w, s, e, n)],
                    "cells": [ds.sizes["lat"], ds.sizes["lon"]],
                    "cell_edges_deg": [round(float(lon.min()) - hn, 4), round(float(lat.min()) - hl, 4),
                                       round(float(lon.max()) + hn, 4), round(float(lat.max()) + hl, 4)]}
    ok["cells cover the requested box"] = bool(lon.min() - hn <= w + 1e-6 and lon.max() + hn >= e - 1e-6
                                               and lat.min() - hl <= s + 1e-6 and lat.max() + hl >= n - 1e-6)
    # 4. units (and everything else schema.validate checks)
    rep = schema.validate(ds)
    out["validation"] = [str(i) for i in rep.issues]
    out["units"] = {v: ds[v].attrs.get("units") for v in sorted(got & want)}
    ok["canonical units, validation without errors"] = rep.ok
    # 5. accumulated variables
    conv = base.CONVENTIONS.get({"arco": "era5_arco", "cds": "era5"}.get(provider, provider), {})
    out["accumulated"] = {v: {"min": float(ds[v].min()), "units": ds[v].attrs.get("units")}
                          for v in ACCUMULATED if v in ds}
    out["convention_quoted"] = conv.get("accumulations", "no entry in adapters.base.CONVENTIONS")
    ok["accumulated variables non-negative"] = all(a["min"] >= 0 for a in out["accumulated"].values())
    # 6. missing data
    out["nan_fraction"] = {v: round(float(ds[v].isnull().mean()), 6) for v in sorted(got)}
    ok["no missing values in the requested variables"] = all(out["nan_fraction"].get(v, 1) == 0 for v in want)
    # 7. (cont.) the offline fetch equals the one that downloaded? both read the same files; check twice
    _, f2 = fetch(provider, c, offline=True)
    ok["cache reused: two offline fetches identical"] = bool(f2.ds.identical(ds))
    # 8. provenance and the intermediate format
    p = io.write_intermediate(ds, Path(work) / f"{provider}.nc", f.provenance)
    probs = provenance.check(p, full=True)
    back = io.open_intermediate(p).load()
    diff = {v: float(np.nanmax(np.abs(back[v].values - ds[v].values.astype("float32"))))
            for v in sorted(got) if "time" in ds[v].dims or v == "orog"}
    rec = json.loads(provenance.record_path(p).read_text(encoding="utf-8"))
    out["provenance"] = {"problems": probs, "inputs": len(rec.get("inputs", [])),
                         "product": rec.get("product"), "max_diff_after_roundtrip": diff}
    ok["provenance record matches the file"] = not probs
    ok["intermediate reopened, equal to float32 precision"] = all(d == 0 for d in diff.values())
    return {"ok": all(ok.values()), "checks": ok, **out}


if __name__ == "__main__":
    work, cases = Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_text(encoding="utf-8"))
    work.mkdir(parents=True, exist_ok=True)
    res = {k: audit(k.split(":")[0], c, work) for k, c in cases.items()}
    print(json.dumps(res, indent=1, default=str))
    sys.exit(0 if all(r["ok"] for r in res.values()) else 1)
