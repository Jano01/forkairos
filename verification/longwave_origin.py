"""Case lw_origin (verification/README.md): where the Río Toro longwave limitation comes from
(source data, conventions or the method). Offline; reads the native result written by the
toro case of integration_offline.py.

    python verification/longwave_origin.py OUT_DIR/toro/result.nc > lw_origin.json

For each clear-sky formula: how often the "cloud part" eps_all - eps_clear is negative at the
source (the method carries it, unclipped, to the target), by month; the source cells and the
pressure levels at the hour of the case (2026-09-12 16:00).
"""
import json
import sys

import pandas as pd

from forkairos import io
from forkairos.scaling import methods

SIG = 5.670374419e-8
src = io.open_intermediate(sys.argv[1]).load()
eps_all = src.rlds / (SIG * src.tas ** 4)
out = {}
for c in ("konzelmann", "gubler"):
    d = eps_all - methods.clear_sky_emissivity(src.tas, src.hurs, c)
    out[c] = {"cloud_term_negative_fraction": round(float((d < 0).mean()), 4),
              "cloud_term_below_-0.1_fraction": round(float((d < -0.1).mean()), 4),
              "cloud_term_min": round(float(d.min()), 3),
              "by_month_negative_fraction": {str(k)[:7]: round(float(v), 3) for k, v in
                                             (d < 0).resample(time="MS").mean().mean(("lat", "lon")).to_series().items()}}
s = src.sel(time=pd.Timestamp("2026-09-12 16:00"))
out["case_hour_source_cells"] = {
    "tas_K": s.tas.round(1).values.tolist(), "hurs_pct": s.hurs.round(1).values.tolist(),
    "rlds": s.rlds.round(1).values.tolist(), "orog": src.orog.round(0).values.tolist(),
    "eps_all": (s.rlds / (SIG * s.tas ** 4)).round(3).values.tolist(),
    "eps_clear_konzelmann": methods.clear_sky_emissivity(s.tas, s.hurs, "konzelmann").round(3).values.tolist()}
out["case_hour_levels"] = {f"{int(p / 100)} hPa": {"hur_mean_pct": round(float(s.hur.sel(plev=p).mean()), 2),
                                                    "hur_min_pct": round(float(s.hur.sel(plev=p).min()), 3),
                                                    "ta_mean_K": round(float(s.ta.sel(plev=p).mean()), 1)}
                           for p in s.plev.values}
out["levels_hur_below_1pct_fraction"] = {f"{int(p / 100)} hPa": round(float((src.hur.sel(plev=p) < 1).mean()), 4)
                                         for p in src.plev.values}
print(json.dumps(out, indent=1))
