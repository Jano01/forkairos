"""Policy for relative humidity above saturation when a forcing is prepared.

A product can give near-surface humidity above saturation over liquid water: WRF-SAAG's
``Q2`` is supersaturated with respect to ``T2`` in cold, stable hours at altitude (``hurs``
up to ~144 % over the El Yeso basin, 17-19 Jun 2020; checked by hand from Q2, T2 and PSFC).
forkairos' validation accepts ``hurs`` up to 105 % and refuses more.

Policies (:data:`POLICIES`):

- ``"error"`` (default): nothing changes; the validation refuses values outside the accepted
  range, as before.
- ``"clip"``: ``hurs`` above 100 % is set to 100 % in the forcing being prepared. The variables
  that depend on it are made consistent at the same values (dew point ``tdps`` = ``tas``;
  specific humidity ``huss`` = saturation at ``tas`` and ``ps``, Magnus over water as
  everywhere in forkairos); ``tas`` and ``ps`` are not touched. Every changed variable gets a
  ``humidity_clip`` step in its history, and the provenance counts what changed. The input
  dataset is not modified (a new one is returned), and an intermediate file is always written
  with the values of the product.

- ``"preserve"``: nothing changes, in the intermediate file or in the forcing: ``hurs`` above
  100 % (and above 105 %) is written as the product gives it. ``tdps`` and ``huss`` are not
  recomputed either, so the humidity variables stay as consistent as the product made them;
  that is checked (``hurs`` recomputed from ``huss``, ``ps``, ``tas`` and from ``tdps``, ``tas``)
  and recorded with the supersaturation (counts, maximum, the largest disagreement), a
  validation warning and a Python warning (:class:`SupersaturationWarning`).

``clip`` is a limit, not a physical method: it removes the vapour above saturation and keeps
no record of where it went. ``preserve`` leaves to the model what to do with supersaturated
air: CHM 1.5.4, for one, limits the relative humidity of each mesh face to 100 % after
interpolating the vapour pressure (``rh_from_obs``; see the user guide).
"""
from __future__ import annotations

import warnings

import numpy as np
import xarray as xr

from forkairos import schema, vocabulary
from forkairos.units import saturation_vapour_pressure

POLICIES = ("error", "clip", "preserve")
LIMIT = 100.0          # %, saturation over liquid water
DEPENDENT = ("tdps", "huss")
CONSISTENT_PCT = 0.5   # %: largest disagreement of hurs with huss or tdps taken as consistent (float32, rounding)


class SupersaturationWarning(UserWarning):
    """Relative humidity above saturation kept as the product gives it (policy ``preserve``)."""


def check_policy(policy: str) -> str:
    if policy not in POLICIES:
        raise ValueError(f"Unknown humidity policy {policy!r}; choose one of {POLICIES}")
    return policy


def above_saturation(ds: xr.Dataset) -> dict:
    """How much of ``hurs`` is above 100 % (counts, maximum)."""
    if "hurs" not in ds:
        return {"values": 0, "above_100": 0, "above_105": 0, "max": None}
    h = ds["hurs"]
    finite = np.isfinite(h.values)
    return {"values": int(finite.sum()), "above_100": int((h > LIMIT).sum()),
            "above_105": int((h > vocab_upper()).sum()),
            "max": float(h.max()) if finite.any() else None}


def consistency(ds: xr.Dataset) -> dict:
    """Largest absolute difference (percentage points) between ``hurs`` and the relative humidity
    recomputed from ``huss``/``ps``/``tas`` and from ``tdps``/``tas`` (Magnus over water), where
    those variables are present."""
    out = {}
    if "hurs" not in ds or "tas" not in ds:
        return out
    if "huss" in ds and "ps" in ds:
        e = ds["huss"] * ds["ps"] / (0.622 + 0.378 * ds["huss"])
        out["huss"] = float(np.nanmax(np.abs(100 * e / saturation_vapour_pressure(ds["tas"]) - ds["hurs"])))
    if "tdps" in ds:
        # not units.relative_humidity_from_dewpoint, which limits to 100 %
        rh = 100 * saturation_vapour_pressure(ds["tdps"]) / saturation_vapour_pressure(ds["tas"])
        out["tdps"] = float(np.nanmax(np.abs(rh - ds["hurs"])))
    return out


def vocab_upper() -> float:
    """Upper bound of ``hurs`` accepted by the validation (105 %)."""
    return vocabulary.VARIABLES["hurs"].valid_range[1]


def apply_policy(ds: xr.Dataset, policy: str = "error", provenance=None) -> xr.Dataset:
    """Apply ``policy`` to ``ds`` and return the dataset to write (see the module docstring).

    With ``"clip"`` the result is recorded in ``provenance`` (a
    :class:`forkairos.provenance.Provenance`), if given: ``config["humidity_policy"]`` and a note."""
    check_policy(policy)
    if policy == "error" or "hurs" not in ds:
        if provenance is not None and "hurs" in ds:
            provenance.config["humidity_policy"] = {"policy": policy}
        return ds
    if policy == "preserve":
        return _preserve(ds, provenance)
    if "huss" in ds and "ps" not in ds:
        raise ValueError("humidity policy 'clip': huss must be recomputed with ps, which is missing")
    if {"tdps", "huss"} & set(ds.data_vars) and "tas" not in ds:
        raise ValueError("humidity policy 'clip': tdps and huss are recomputed from tas, which is missing")
    info = above_saturation(ds)
    mask = ds["hurs"] > LIMIT
    n = info["above_100"]
    record = {"policy": "clip", "limit_percent": LIMIT, "values": info["values"], "clipped": n,
              "clipped_fraction": n / info["values"] if info["values"] else 0.0,
              "above_105_before": info["above_105"], "max_before": info["max"], "changed": []}
    if n == 0:
        if provenance is not None:
            provenance.config["humidity_policy"] = record
        return ds
    out = ds.copy()
    step = f"humidity_clip: limited to saturation where hurs > {LIMIT:g} % ({n} values, policy 'clip')"

    out["hurs"] = schema.with_history(ds["hurs"].where(~mask, LIMIT), step, base=ds["hurs"])
    record["changed"].append("hurs")
    if "tdps" in ds:
        # at 100 % the dew point is the air temperature (Magnus inverted at saturation)
        out["tdps"] = schema.with_history(ds["tdps"].where(~mask, ds["tas"]),
                                          "humidity_clip: tdps = tas where hurs was limited", base=ds["tdps"])
        record["changed"].append("tdps")
    if "huss" in ds:
        e = saturation_vapour_pressure(ds["tas"])
        q_sat = 0.622 * e / (ds["ps"] - 0.378 * e)
        out["huss"] = schema.with_history(ds["huss"].where(~mask, q_sat),
                                          "humidity_clip: huss = saturation at tas and ps where hurs was limited",
                                          base=ds["huss"])
        record["changed"].append("huss")
    for v in record["changed"]:
        out[v] = out[v].assign_attrs({k: a for k, a in ds[v].attrs.items() if k != schema.HISTORY_ATTR}
                                     | {schema.HISTORY_ATTR: out[v].attrs[schema.HISTORY_ATTR]})
    if provenance is not None:
        provenance.config["humidity_policy"] = record
        provenance.notes.append(
            f"Humidity policy 'clip': hurs above {LIMIT:g} % set to {LIMIT:g} % in {n} of {info['values']} values "
            f"({100 * record['clipped_fraction']:.3g} %; maximum before {info['max']:.4g} %, "
            f"{info['above_105']} values above {vocab_upper():g} %); made consistent: "
            f"{', '.join(record['changed'])}; tas and ps unchanged. The input data keep the product's values")
    return out


def _preserve(ds: xr.Dataset, provenance=None) -> xr.Dataset:
    """Policy ``preserve``: the dataset unchanged; the supersaturation and the consistency of the
    humidity variables recorded, with a warning if there is any value above 100 %."""
    info = above_saturation(ds)
    agree = consistency(ds)
    record = {"policy": "preserve", "values": info["values"], "above_100": info["above_100"],
              "above_100_fraction": info["above_100"] / info["values"] if info["values"] else 0.0,
              "above_105": info["above_105"], "max": info["max"],
              "consistency_max_difference_pct": agree, "consistent": all(v <= CONSISTENT_PCT for v in agree.values())}
    if provenance is not None:
        provenance.config["humidity_policy"] = record
    if info["above_100"]:
        msg = (f"Humidity policy 'preserve': hurs above {LIMIT:g} % kept as the product gives it in "
               f"{info['above_100']} of {info['values']} values ({100 * record['above_100_fraction']:.3g} %; "
               f"maximum {info['max']:.4g} %, {info['above_105']} values above {vocab_upper():g} %); "
               "tdps and huss not recomputed")
        if agree:
            msg += "; largest disagreement of hurs with " + ", ".join(f"{k} {v:.2g} points" for k, v in agree.items())
        if provenance is not None:
            provenance.notes.append(msg)
        warnings.warn(msg, SupersaturationWarning, stacklevel=3)
    if agree and not record["consistent"]:
        warnings.warn(f"Humidity policy 'preserve': hurs disagrees with {agree} (percentage points) in the "
                      "product itself; nothing was changed", SupersaturationWarning, stacklevel=3)
    return ds


# --------------------------------------------------------------------------- negative humidity
# WRF-SAAG's Q2 (a mixing ratio) is negative at isolated cells and hours (June 2020: 55 values,
# checked against complete original files read with netCDF4). A separate choice from the
# supersaturation policy above.
NEGATIVE_POLICIES = ("error", "clip_zero", "interpolate")
MAX_GAP_H = 3          # hours: longest run of invalid values ``interpolate`` fills (an operational choice [P])
_RECORD_CHANGES = 200  # changed values listed one by one in the provenance


def check_negative_policy(policy: str) -> str:
    if policy not in NEGATIVE_POLICIES:
        raise ValueError(f"Unknown negative-humidity policy {policy!r}; choose one of {NEGATIVE_POLICIES}")
    return policy


def _runs(bad: np.ndarray) -> list[tuple[int, int]]:
    """(start, stop) of the runs of True in a 1-D boolean array."""
    d = np.diff(np.concatenate([[0], bad.astype("i1"), [0]]))
    return list(zip(np.nonzero(d == 1)[0], np.nonzero(d == -1)[0]))


def treat_negative(q: xr.DataArray, policy: str = "error", max_gap: int = MAX_GAP_H,
                   name: str = "Q2") -> tuple[xr.DataArray, dict]:
    """Negative values of a humidity field ``q`` (dims time + two spatial dims, hourly).

    - ``"error"``: nothing changes (the validation refuses what follows from them);
    - ``"clip_zero"``: set to 0;
    - ``"interpolate"``: linear in time, cell by cell, only for runs of at most ``max_gap``
      hours with a valid value just before and just after; any other run is refused (with
      what it would need), and nothing is changed.

    Returns the field and a record of every change (counts, cells, hours, the values before and
    after, the first :data:`_RECORD_CHANGES` one by one). The input is not modified."""
    check_negative_policy(policy)
    a = q.values
    bad = np.isfinite(a) & (a < 0)
    rec = {"policy": policy, "field": name, "values": int(np.isfinite(a).sum()), "negative": int(bad.sum()),
           "hours": int(bad.reshape(bad.shape[0], -1).any(axis=1).sum()),
           "cells": int(bad.any(axis=0).sum()), "min": float(a[bad].min()) if bad.any() else None}
    if policy == "error" or not bad.any():
        return q, rec
    t = q["time"].values
    if policy == "clip_zero":
        new = np.where(bad, 0.0, a)
        idx = list(zip(*np.nonzero(bad)))
    else:
        rec["max_gap_h"] = int(max_gap)
        new = a.copy()
        idx, refused = [], []
        for j, i in zip(*np.nonzero(bad.any(axis=0))):
            col = a[:, j, i]
            for s, e in _runs(bad[:, j, i]):
                n = e - s
                ok = n <= max_gap and s > 0 and e < len(col) and np.isfinite(col[s - 1]) and np.isfinite(col[e]) \
                    and col[s - 1] >= 0 and col[e] >= 0
                if not ok:
                    refused.append({"cell": [int(j), int(i)], "first": str(t[s]), "hours": int(n),
                                    "edge": bool(s == 0 or e == len(col))})
                    continue
                w = np.arange(1, n + 1) / (n + 1)
                new[s:e, j, i] = col[s - 1] + w * (col[e] - col[s - 1])
                idx += [(k, j, i) for k in range(s, e)]
        if refused:
            longest = max(r["hours"] for r in refused)
            raise ValueError(
                f"negative-humidity policy 'interpolate': {len(refused)} runs of negative {name} cannot be "
                f"interpolated (longest {longest} h, max_gap {max_gap} h; at the period edge: "
                f"{sum(r['edge'] for r in refused)}); first: {refused[0]}. Use a larger max_gap, 'clip_zero', "
                "or a longer period")
    rec["changed"] = len(idx)
    rec["changes"] = [{"time": str(t[k]), "cell": [int(j), int(i)], "before": float(a[k, j, i]),
                       "after": float(new[k, j, i])} for k, j, i in idx[:_RECORD_CHANGES]]
    rec["after_min"], rec["after_max"] = (float(min(c["after"] for c in rec["changes"])),
                                          float(max(c["after"] for c in rec["changes"])))
    return q.copy(data=new), rec
