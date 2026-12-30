"""Negative Q2 of WRF-SAAG: the two treatments against the neighbouring values (case q2_negative).

    python q2_negative_compare.py CACHE START END WINDOW [--json OUT]

Reads the window's hourly files of a forkairos cache (read only) and, for every negative ``Q2``:

- its run in time at that cell (how many consecutive hours);
- what ``clip_zero`` gives (0) and what ``interpolate`` gives for ``max_gap`` 1, 2, 3, 6 and 12 h
  (:func:`forkairos.humidity.treat_negative`, the code the adapter uses), or that it refuses;
- a reference that no treatment uses: the mean of the valid values of the 8 neighbouring cells
  in the same hour, and the values of the cell one hour before and after;
- the same in relative humidity over water (with the cell's ``T2`` and ``PSFC``).

Nothing here is a method of forkairos: the reference only says which treatment stays closer to
what the product has around the invalid value.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import humidity
from forkairos.units import saturation_vapour_pressure


def rh(q, t, p):
    """Relative humidity (%) over water from a mixing ratio, as the adapter derives it."""
    s = q / (1 + q)
    e = s * p / (0.622 + 0.378 * s)
    return 100 * e / saturation_vapour_pressure(t)


def load(cache: Path, start: str, end: str, window):
    j0, j1, i0, i1 = window
    tag = f"{j0}_{j1}_{i0}_{i1}"
    stamps = pd.date_range(pd.Timestamp(start), pd.Timestamp(end) + pd.Timedelta("1D"), freq="1h")
    arr = {n: [] for n in ("Q2", "T2", "PSFC")}
    for t in stamps:
        f = sorted(cache.glob(f"saag_{t:%Y%m%d%H}_{tag}_*.nc"))[0]
        with xr.open_dataset(f) as ds:
            for n in arr:
                arr[n].append(ds[n].values.astype("f8"))
    return stamps, {n: np.stack(v) for n, v in arr.items()}


def main(cache, start, end, window):
    stamps, a = load(Path(cache), start, end, window)
    q, T, P = a["Q2"], a["T2"], a["PSFC"]
    da = xr.DataArray(q, dims=("time", "south_north", "west_east"), coords={"time": stamps})
    bad = q < 0
    # interpolate cell by cell for each max_gap (a refused run leaves NaN there)
    interp = {}
    for g in (1, 2, 3, 6, 12):
        out = np.full(q.shape, np.nan)
        for j, i in zip(*np.nonzero(bad.any(axis=0))):
            col = da[:, j:j + 1, i:i + 1]
            for s, e in humidity._runs(bad[:, j, i]):
                piece = col[max(s - 1, 0):e + 1]
                try:
                    f, _ = humidity.treat_negative(piece, "interpolate", g)
                    out[s:e, j, i] = f.values[(1 if s > 0 else 0):, 0, 0][:e - s]
                except ValueError:
                    pass
        interp[g] = out
    rows = []
    nt, ny, nx = q.shape
    for k, j, i in zip(*np.nonzero(bad)):
        run = next((e - s) for s, e in humidity._runs(bad[:, j, i]) if s <= k < e)
        nb = [(k, jj, ii) for jj in range(j - 1, j + 2) for ii in range(i - 1, i + 2)
              if (jj, ii) != (j, i) and 0 <= jj < ny and 0 <= ii < nx and not bad[k, jj, ii]]
        ref = float(np.mean([q[x] for x in nb])) if nb else np.nan
        refrh = float(np.mean([rh(q[x], T[x], P[x]) for x in nb])) if nb else np.nan
        row = {"time": str(stamps[k]), "cell": [int(window[0] + j), int(window[2] + i)], "run_h": int(run),
               "Q2": float(q[k, j, i]), "T2": float(T[k, j, i]), "PSFC": float(P[k, j, i]),
               "neighbours_valid": len(nb), "neighbours_mean_Q2": ref, "neighbours_mean_rh": refrh,
               "neighbours_min_Q2": float(min(q[x] for x in nb)) if nb else None,
               "before_Q2": float(q[k - 1, j, i]) if k > 0 else None,
               "after_Q2": float(q[k + 1, j, i]) if k + 1 < nt else None,
               "clip_zero": {"Q2": 0.0, "rh": 0.0, "abs_diff_Q2": abs(0.0 - ref), "abs_diff_rh": abs(0.0 - refrh)}}
        for g, out in interp.items():
            v = out[k, j, i]
            row[f"interpolate_{g}h"] = (None if np.isnan(v) else
                                        {"Q2": float(v), "rh": float(rh(v, T[k, j, i], P[k, j, i])),
                                         "abs_diff_Q2": abs(float(v) - ref),
                                         "abs_diff_rh": abs(float(rh(v, T[k, j, i], P[k, j, i])) - refrh)})
        rows.append(row)
    runs = [r["run_h"] for r in rows]

    def summary(key):
        got = [r[key] for r in rows if r.get(key)]
        if not got:
            return {"values": 0}
        d = np.array([x["abs_diff_Q2"] for x in got]), np.array([x["abs_diff_rh"] for x in got])
        return {"values": len(got), "of": len(rows), "median_abs_diff_Q2": float(np.median(d[0])),
                "max_abs_diff_Q2": float(d[0].max()), "median_abs_diff_rh": float(np.median(d[1])),
                "max_abs_diff_rh": float(d[1].max())}

    return {"period": [start, end], "window": list(window), "negative": len(rows),
            "runs_h_histogram": {int(k): int(v) for k, v in zip(*np.unique(runs, return_counts=True))},
            "neighbours_mean_Q2_median": float(np.nanmedian([r["neighbours_mean_Q2"] for r in rows])),
            "neighbours_mean_rh_median": float(np.nanmedian([r["neighbours_mean_rh"] for r in rows])),
            "clip_zero": summary("clip_zero"),
            **{f"interpolate_{g}h": summary(f"interpolate_{g}h") for g in interp},
            "values": rows}


if __name__ == "__main__":
    args = sys.argv[1:]
    out = None
    if "--json" in args:
        i = args.index("--json")
        out = args[i + 1]
        del args[i:i + 2]
    res = main(args[0], args[1], args[2], tuple(int(v) for v in args[3].split(",")))
    text = json.dumps(res, indent=1, default=str)
    print(text)
    if out:
        Path(out).write_text(text)
