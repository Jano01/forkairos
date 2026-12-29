"""Decide whether two forcing files are equivalent **for CHM 1.5.4**, from what CHM reads.

What CHM 1.5.4 reads (source, tag 1.5.4 of github.com/Chrismarsh/CHM, read 29-dic-2026):

- variables by ``standard_name``, mapped in ``src/timeseries/CF_names.hpp`` (the nine below);
  a variable whose ``standard_name`` is not mapped is ignored (``metdata.cpp``, "Could not remap");
  two variables with the same mapped name are an error;
- the cell altitude from the variable with ``standard_name = geopotential_height``
  (``netcdf.cpp``), at the first step;
- latitude and longitude from the coordinates with those ``standard_name``s;
- time from the coordinate with ``standard_name = time``: its ``units`` must start with
  hours/days/minutes/seconds and split in 3 or 4 words; the step from ``delta_t`` or from the
  first two stamps;
- ``units`` of a variable only for three conversions (``metdata.cpp``, 874-893): ``p`` given in
  ``m`` is multiplied by 1000, ``t`` in ``K`` gets -273.15, ``rh`` in ``1`` is multiplied by 100.
  Any other unit string is not used: ``W m-2`` and ``Wm-2`` are the same to CHM.

Tolerances (values in the units of the files):

- values: |a - b| <= 1e-9 + 1e-9 |b|. Unit round trips in float64 (C -> K -> C) leave about
  1e-14; any real transformation, or a float32 storage (relative 6e-8), exceeds the tolerance.
- coordinates: 1e-5 degree (about 1 m; float32 coordinates differ by up to 1.5e-6 degree, and
  the grid spacing is 0.05 degree, 5000 times larger).
- time: the same instants, exactly; the same step.
- missing values: the same positions.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

CHM_NAMES = {"air_temperature": "t", "relative_humidity": "rh", "air_temperature_lapse_rate": "t_lapse_rate",
             "wind_from_direction": "vw_dir", "wind_speed": "U_R", "surface_air_pressure": "press",
             "surface_downwelling_longwave_flux": "Qli", "surface_downwelling_shortwave_flux": "Qsi",
             "precipitation_amount": "p"}
ELEVATION = "geopotential_height"
RTOL = ATOL = 1e-9
COORD_TOL = 1e-5
CALENDARS = {"standard", "gregorian", "proleptic_gregorian"}   # the same after 1582


def _by_standard_name(ds: xr.Dataset) -> tuple[dict[str, str], list[str]]:
    seen, dup = {}, []
    for v in ds.data_vars:
        sn = ds[v].attrs.get("standard_name")
        if sn in CHM_NAMES or sn == ELEVATION:
            if sn in seen:
                dup.append(sn)
            seen[sn] = v
    return seen, dup


def _coord(ds: xr.Dataset, sn: str) -> str | None:
    return next((c for c in ds.variables if ds[c].attrs.get("standard_name") == sn), None)


def chm_unit_effect(standard_name: str, unit: str) -> str:
    """What CHM 1.5.4 does with the unit string of a variable."""
    if standard_name == "precipitation_amount" and unit == "m":
        return "x1000"
    if standard_name == "air_temperature" and unit == "K":
        return "-273.15"
    if standard_name == "relative_humidity" and unit == "1":
        return "x100"
    return "as is"


def _time_units_ok(units: str) -> bool:
    words = units.split(" ")
    return bool(words) and words[0] in ("hours", "days", "minutes", "seconds") and len(words) in (3, 4)


def compare(candidate: str, reference: str) -> dict:
    """Checks, each passed or not, and the verdict ``equivalent``. Only the period of
    ``candidate`` is compared; ``reference`` must cover it."""
    a = xr.open_dataset(candidate, decode_times=True)
    b_all = xr.open_dataset(reference, decode_times=True)
    checks, info = {}, {}

    def put(name, ok, detail=""):
        checks[name] = {"ok": bool(ok), "detail": detail}

    # time
    ta, tb = _coord(a, "time"), _coord(b_all, "time")
    put("time coordinate found by standard_name", ta and tb, f"{ta}, {tb}")

    def done():
        for ds in (a, b_all):
            ds.close()
        return {"equivalent_for_chm_1_5_4": all(c["ok"] for c in checks.values()), "checks": checks,
                "info": info, "tolerances": {"values_atol": ATOL, "values_rtol": RTOL, "coordinates_degree": COORD_TOL}}
    if not (ta and tb):
        return done()
    raw_a = xr.open_dataset(candidate, decode_times=False)
    raw_b = xr.open_dataset(reference, decode_times=False)
    ua, ub = raw_a[ta].attrs.get("units", ""), raw_b[tb].attrs.get("units", "")
    raw_a.close()
    raw_b.close()
    put("time units readable by CHM", _time_units_ok(ua) and _time_units_ok(ub), f"{ua!r}; {ub!r}")
    ca = a[ta].encoding.get("calendar", "standard")
    cb = b_all[tb].encoding.get("calendar", "standard")
    put("calendar compatible", ca in CALENDARS and cb in CALENDARS, f"{ca}; {cb}")
    t = a[ta].values
    covered = t[0] >= b_all[tb].values[0] and t[-1] <= b_all[tb].values[-1]
    put("reference covers the candidate period", covered,
        f"{str(t[0])[:16]}..{str(t[-1])[:16]} in {str(b_all[tb].values[0])[:16]}..{str(b_all[tb].values[-1])[:16]}")
    b = b_all.sel({tb: slice(t[0], t[-1])})
    same_t = len(b[tb]) == len(t) and bool((b[tb].values == t).all())
    put("same time stamps", same_t, f"{len(t)} and {len(b[tb])} stamps")
    if not same_t:                       # values cannot be compared stamp by stamp
        return done()
    da, db = np.diff(t[:2]), np.diff(b[tb].values[:2])
    put("same time step", bool((da == db).all()), f"{da} and {db}")

    # space
    for sn in ("latitude", "longitude"):
        x, y = _coord(a, sn), _coord(b, sn)
        if x is None or y is None or a[x].shape != b[y].shape:
            put(f"same {sn} (tolerance {COORD_TOL} degree)", False, f"coordinates {x}, {y}")
            continue
        md = float(np.abs(a[x].values - b[y].values).max())
        put(f"same {sn} (tolerance {COORD_TOL} degree)", md <= COORD_TOL, f"max diff {md:.3g}")

    # variables
    sa, dupa = _by_standard_name(a)
    sb, dupb = _by_standard_name(b)
    put("no duplicated standard_name", not dupa and not dupb, f"{dupa}; {dupb}")
    put("same variables seen by CHM", set(sa) == set(sb),
        f"only candidate: {sorted(set(sa) - set(sb))}; only reference: {sorted(set(sb) - set(sa))}")
    info["ignored_by_chm"] = {"candidate": sorted(set(a.data_vars) - set(sa.values())),
                              "reference": sorted(set(b.data_vars) - set(sb.values()))}
    info["variables"] = {}
    for sn in sorted(set(sa) & set(sb)):
        va, vb = a[sa[sn]], b[sb[sn]]
        name = CHM_NAMES.get(sn, "z")
        d = {"names": [sa[sn], sb[sn]], "units": [va.attrs.get("units"), vb.attrs.get("units")]}
        if va.dims != vb.dims:
            put(f"{name}: same dimensions", False, f"{va.dims}; {vb.dims}")
            continue
        put(f"{name}: same dimensions", True, str(va.dims))
        ea = chm_unit_effect(sn, str(va.attrs.get("units", "")))
        eb = chm_unit_effect(sn, str(vb.attrs.get("units", "")))
        put(f"{name}: same unit effect in CHM", ea == eb, f"{d['units']} -> {ea}; {eb}")
        x, y = va.values.astype("float64"), vb.values.astype("float64")
        nan_same = bool((np.isnan(x) == np.isnan(y)).all())
        put(f"{name}: same missing values", nan_same, f"{int(np.isnan(x).sum())} and {int(np.isnan(y).sum())}")
        m = ~(np.isnan(x) | np.isnan(y))
        diff = np.abs(x[m] - y[m])
        ok = bool((diff <= ATOL + RTOL * np.abs(y[m])).all())
        d["max_abs_diff"] = float(diff.max()) if diff.size else 0.0
        put(f"{name}: same values (tolerance {ATOL} + {RTOL}|ref|)", ok, f"max diff {d['max_abs_diff']:.3g}")
        d["unit_strings_differ"] = d["units"][0] != d["units"][1]
        info["variables"][name] = d
    return done()
