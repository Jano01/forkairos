"""Derive a CHM configuration from the reference run, changing only what the test needs.

    python3 armar_json_fk.py REFERENCE_JSON CASE FORCING OUT_JSON [--start S --end E] [--outputs a,b,c]

Everything else (modules, parameters, mesh, output variables, checkpoint) stays as in the
reference JSON, so a difference in the output can only come from the forcing. Changed:
prj_name and the UGRID base name (CASE), the point output file, forcing.file, and, if given,
startdate/enddate (CHM format YYYYMMDDTHHMMSS), and, for a diagnostic run only, the UGRID
output variables (--outputs; the model configuration does not change).
"""
import argparse
import json

ap = argparse.ArgumentParser()
ap.add_argument("reference")
ap.add_argument("case")
ap.add_argument("forcing")
ap.add_argument("out")
ap.add_argument("--start")
ap.add_argument("--end")
ap.add_argument("--outputs", help="comma-separated UGRID output variables (diagnostic runs)")
a = ap.parse_args()

c = json.load(open(a.reference))
changed = {"option.prj_name": [c["option"]["prj_name"], a.case],
           "output.ugrid.base_name": [c["output"]["ugrid"]["base_name"], a.case],
           "forcing.file": [c["forcing"]["file"], a.forcing]}
c["option"]["prj_name"] = a.case
c["output"]["ugrid"]["base_name"] = a.case
c["forcing"]["file"] = a.forcing
for k, v in c["output"].items():
    if isinstance(v, dict) and "file" in v:
        changed[f"output.{k}.file"] = [v["file"], f"{k.lower()}_{a.case}.txt"]
        v["file"] = f"{k.lower()}_{a.case}.txt"
for key, val in (("startdate", a.start), ("enddate", a.end)):
    if val:
        changed[f"option.{key}"] = [c["option"][key], val]
        c["option"][key] = val
if a.outputs:
    new = [v for v in a.outputs.split(",") if v]
    changed["output.ugrid.variables"] = [c["output"]["ugrid"]["variables"], new]
    c["output"]["ugrid"]["variables"] = new
json.dump(c, open(a.out, "w"), indent=4)
print(json.dumps(changed, indent=1))
