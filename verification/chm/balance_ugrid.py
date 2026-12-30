"""Snow mass balance of a CHM run on its mesh, from a diagnostic UGRID output (variables swe,
p_snow, drift_mass, delta_avalanche_mass, sum_drift, sum_subl, sum_melt, sum_snowpack_subl,
U_R, U_2m_above_srf; see armar_json_fk.py --outputs). Runs where CHM ran (python3 with netCDF4
and numpy only).

    python3 balance_ugrid.py RUN.nc [--json OUT.json]

Areas: horizontal triangle areas from the node longitudes/latitudes (local equirectangular
projection, good to ~0.1 % over the ~80 km of the mesh). Domain values are area-weighted means
(mm = kg m-2). CHM writes its outputs quantized to 4 significant digits (BitGroom), which
limits the closure of the balance. The meaning and sign of drift_mass and delta_avalanche_mass
(mass change of the step in the face, kg m-2) are read from the data: their domain sum is
close to zero if they only move snow.

Checked on the El Yeso runs (29-dic-2026): the domain change of SWE closes with p_snow +
drift_mass (sublimation of blowing snow is inside drift_mass [H]); delta_avalanche_mass is signed
(negative where snow leaves, positive where it lands) but its scale does not equal the SWE change
of the face, so its unit is not established [T] and it is not used as an amount. The largest
one-hour SWE increases are therefore split into snowfall (p_snow), wind transport (drift_mass) and
the remainder, which is compared with where delta_avalanche_mass is positive (avalanche deposit).
"""
import argparse
import json

import netCDF4
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("run")
ap.add_argument("--json")
ap.add_argument("--threshold", type=float, default=100.0, help="mm in one hour counted as an extreme increase")
a = ap.parse_args()

R = 6371008.8
with netCDF4.Dataset(a.run) as n:
    nodes = n["Mesh2_face_nodes"][:]
    lon, lat = n["Mesh2_node_x"][:], n["Mesh2_node_y"][:]
    lat0 = np.radians(np.nanmean(lat))
    x = R * np.cos(lat0) * np.radians(lon)
    y = R * np.radians(lat)
    xa, ya = x[nodes], y[nodes]
    area = 0.5 * np.abs((xa[:, 1] - xa[:, 0]) * (ya[:, 2] - ya[:, 0]) - (xa[:, 2] - xa[:, 0]) * (ya[:, 1] - ya[:, 0]))
    z = n["Mesh2_face_z"][:]
    names = [v for v in ("swe", "p_snow", "p", "drift_mass", "delta_avalanche_mass", "sum_drift", "sum_subl",
                         "sum_melt", "sum_snowpack_subl", "U_R", "U_2m_above_srf") if v in n.variables]
    d = {v: np.ma.filled(n[v][:].astype("float64"), np.nan) for v in names}
    nt = d["swe"].shape[0]

w = area / area.sum()


def dmean(a2):
    return float(np.nansum(a2 * w))


swe = d["swe"]
res = {"run": a.run, "faces": int(len(area)), "area_km2": float(area.sum() / 1e6), "steps": nt,
       "variables": names,
       "domain_mean_mm": {"swe_first": dmean(swe[0]), "swe_last": dmean(swe[-1]),
                          "swe_change": dmean(swe[-1] - swe[0])}}
dm = res["domain_mean_mm"]
for v in ("p_snow", "p", "drift_mass", "delta_avalanche_mass"):
    if v in d:
        dm[f"{v}_sum_steps_2_to_last"] = dmean(np.nansum(d[v][1:], axis=0))
for v in ("sum_drift", "sum_subl", "sum_melt", "sum_snowpack_subl"):
    if v in d:
        dm[f"{v}_last_minus_first"] = dmean(d[v][-1] - d[v][0])
        dm[f"{v}_last"] = dmean(d[v][-1])
terms = [dm.get(k, 0.0) for k in ("p_snow_sum_steps_2_to_last", "drift_mass_sum_steps_2_to_last")]
dm["residual_swe_change_minus_snowfall_and_drift"] = dm["swe_change"] - sum(terms)

inc = swe[1:] - swe[:-1]                                  # step k -> k+1
res["one_hour_increase_mm"] = {"max": float(np.nanmax(inc)), "p99_9": float(np.nanpercentile(inc, 99.9)),
                               f"face_steps_above_{a.threshold:g}": int((inc > a.threshold).sum()),
                               "fraction_of_face_steps": float((inc > a.threshold).mean())}
ext = inc > a.threshold
if ext.any():
    k, f = np.nonzero(ext)
    total = np.nansum(inc[k, f])
    att = {v: float(np.nansum(d[v][k + 1, f]) / total) for v in ("p_snow", "drift_mass") if v in d}
    att["remainder"] = 1.0 - sum(att.values())
    if "delta_avalanche_mass" in d:
        rest = inc[k, f] - sum(d[v][k + 1, f] for v in ("p_snow", "drift_mass") if v in d)
        dep = d["delta_avalanche_mass"][k + 1, f] > 0
        att["remainder_in_face_steps_with_avalanche_deposit"] = float(np.nansum(rest[dep]) / np.nansum(rest))
        att["face_steps_with_avalanche_deposit"] = float(dep.mean())
    res["extreme_increases"] = {
        "share_of_the_increase_by_term": att,
        "face_altitude_m": [float(np.nanmin(z[f])), float(np.nanmedian(z[f])), float(np.nanmax(z[f]))],
        "faces": int(len(np.unique(f))), "area_fraction": float(w[np.unique(f)].sum())}
    top = []
    for i in np.argsort(inc[ext])[::-1][:5]:
        kk, ff = int(k[i]), int(f[i])
        top.append({"face": ff, "step": kk + 1, "z_m": float(z[ff]), "swe_before": float(swe[kk, ff]),
                    "swe_after": float(swe[kk + 1, ff]),
                    **{v: float(d[v][kk + 1, ff]) for v in ("p_snow", "drift_mass", "delta_avalanche_mass",
                                                            "U_R", "U_2m_above_srf") if v in d}})
    res["largest"] = top
for v in ("U_R", "U_2m_above_srf"):
    if v in d:
        res[f"{v}_m_s"] = {"max": float(np.nanmax(d[v])), "p99": float(np.nanpercentile(d[v], 99)),
                           "domain_mean": float(np.nanmean([dmean(d[v][t]) for t in range(nt)]))}
print(json.dumps(res, indent=1))
if a.json:
    with open(a.json, "w") as fh:
        json.dump(res, fh, indent=1)
