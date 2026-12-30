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

``clip`` is a limit, not a physical method: it removes the vapour above saturation and keeps
no record of where it went.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

from forkairos import schema, vocabulary
from forkairos.units import saturation_vapour_pressure

POLICIES = ("error", "clip")
LIMIT = 100.0          # %, saturation over liquid water
DEPENDENT = ("tdps", "huss")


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
