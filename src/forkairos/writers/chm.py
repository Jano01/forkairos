"""Writer for CHM 1.5 (CF forcing on a regular lat-lon grid).

Matches the format SnowDA7 runs with (``tools/forzante/preparar_forzante_cf.py``,
``docs/FORZANTE.md``): dimensions ``time`` (unlimited, proleptic Gregorian),
``latitude`` and ``longitude`` (1D); CHM 1.5 recognises variables by their
``standard_name`` and **does not convert units**, so units are those CHM's
modules assume.

CHM scales the forcing itself (lapse rates, terrain radiation, WindNinja):
write the product on its native grid, not a forkairos-scaled grid.
"""
from __future__ import annotations

from pathlib import Path

import xarray as xr

from forkairos import schema
from forkairos.io import atomic_target
from forkairos.provenance import WRITE_ID_ATTR, Provenance, new_write_id

# canonical -> (CHM name, standard_name as in SnowDA7, units written, factor, offset)
VARS = {
    "tas": ("t", "air_temperature", "C", 1.0, -273.15),
    "hurs": ("rh", "relative_humidity", "%", 1.0, 0.0),
    # precipitation: CHM takes it as mm per model step (FSM divides p_rain/p_snow by dt, and
    # dt is the spacing of the forcing; CHM develop, checked 28-dic-2026): the factor is the step
    "pr": ("p", "precipitation_amount", "mm/hr", None, 0.0),
    "sfcWind": ("u", "wind_speed", "m/s", 1.0, 0.0),
    "sfcWindDir": ("vw_dir", "wind_from_direction", "degree", 1.0, 0.0),
    "ps": ("press", "surface_air_pressure", "Pa", 1.0, 0.0),
    "rsds": ("Qsi", "surface_downwelling_shortwave_flux", "W m-2", 1.0, 0.0),
    # Qli: checked in CHM (develop, 22-dec-2026), read by Longwave_from_obs and lw_no_lapse
    "rlds": ("Qli", "surface_downwelling_longwave_flux", "W m-2", 1.0, 0.0),
    "tas_lapse_rate": ("t_lapse_rate", "air_temperature_lapse_rate", "C/m", 1.0, 0.0),
}
REQUIRED = ("tas", "hurs", "pr", "sfcWind", "sfcWindDir", "rsds")


UNDEFINED_DIRECTION = ("error", "persist")


def write(ds: xr.Dataset, path: str | Path, provenance: Provenance, lapse_rate: float | None = None,
          dtype: str = "float64", undefined_direction: str | float = "error",
          allow_corrected: bool = False, humidity: str = "error") -> Path:
    """Write ``ds`` (dims time/lat/lon) as a CHM 1.5 forcing file.

    ``lapse_rate`` (K m-1): constant ``t_lapse_rate`` when the dataset has none.
    Without either, ``t_lapse_rate`` is omitted and CHM must use ``t_no_lapse``
    or another temperature module (noted in the provenance).

    ``undefined_direction``: CHM needs a value of ``vw_dir`` everywhere, but a calm (or a
    mean vector that cancels) has no direction (NaN in the intermediate format).
    ``"error"`` (default) refuses; ``"persist"`` keeps, at each cell, the last defined
    direction (the next one before the first); a number (degrees) puts that value. The cases
    are counted in the provenance. With a null vector the direction does not move air, so
    the choice matters only to CHM's wind modules.

    ``humidity``: ``"error"`` (default) refuses ``hurs`` above 105 %; ``"clip"`` limits it to
    100 % in the file written; ``"preserve"`` writes it as it is, with a warning. Both are recorded
    in the provenance (:func:`forkairos.humidity.apply_policy`). CHM 1.5.4's ``rh_from_obs``
    limits the humidity of each face to 100 % after interpolating the vapour pressure.
    """
    from forkairos.humidity import apply_policy
    ds = apply_policy(ds, humidity, provenance)
    rep = schema.validate(ds, require=REQUIRED, humidity="preserve" if humidity == "preserve" else "error")
    rep.raise_if_errors()
    if not {"lat", "lon"} <= set(ds.dims):
        raise ValueError("CHM needs a regular lat-lon grid (dims lat, lon): write the product's native grid")
    corrected = {v: sorted(schema.history_categories(ds[v]) & set(schema.REPEAT_GUARDED))
                 for v in VARS if v in ds}
    corrected = {v: c for v, c in corrected.items() if c}
    if corrected or ds.attrs.get("scaled_to"):
        what = "; ".join(f"{v}: {', '.join(c)}" for v, c in corrected.items()) or "scaled_to set"
        if not allow_corrected:
            raise ValueError(f"CHM applies its own altitude and terrain corrections; these variables already "
                             f"have them ({what}). Write the product's native grid, or pass "
                             "allow_corrected=True if CHM's corrections are switched off")
        provenance.notes.append(f"WARNING: CHM forcing written with already corrected variables ({what}); "
                                "CHM's own corrections must be switched off (allow_corrected=True)")

    times = ds.indexes["time"]          # constant step: checked by schema.validate above
    step_s = float((times[1] - times[0]).total_seconds()) if len(times) > 1 else 3600.0
    if step_s != 3600.0:
        provenance.notes.append(f"Time step {step_s:g} s: CHM takes it from the file (dt = {step_s:g} s); "
                                f"p is mm per {step_s / 3600:g} h step")

    if "sfcWindDir" in ds and bool(ds["sfcWindDir"].isnull().any()):
        n = int(ds["sfcWindDir"].isnull().sum())
        if undefined_direction == "error":
            raise ValueError(f"{n} undefined wind directions (calm or null mean vector): CHM needs vw_dir "
                             "everywhere; pass undefined_direction='persist' or a value in degrees")
        if undefined_direction == "persist":
            d = ds["sfcWindDir"].ffill("time").bfill("time")
            if bool(d.isnull().any()):
                raise ValueError("undefined_direction='persist': some cells have no defined direction at all")
            how_ = "the last defined direction of the cell (the next one before the first)"
        else:
            d = ds["sfcWindDir"].fillna(float(undefined_direction))
            how_ = f"{float(undefined_direction):g} degrees"
        ds = ds.assign(sfcWindDir=d.assign_attrs(ds["sfcWindDir"].attrs))
        provenance.notes.append(f"vw_dir: {n} undefined directions ({100 * n / d.size:.3g} %) set to {how_} "
                                f"(undefined_direction={undefined_direction!r})")

    out = xr.Dataset()
    for canon, (name, std, units, factor, offset) in VARS.items():
        if canon in ds:
            if factor is None:                       # amount per step
                factor = step_s
                units = units if step_s == 3600.0 else "mm"
            da = ds[canon] * factor + offset
            da.attrs = {"standard_name": std, "units": units, "long_name": ds[canon].attrs.get("long_name", "")}
            out[name] = da
    if "t_lapse_rate" not in out:
        if lapse_rate is not None:
            out["t_lapse_rate"] = xr.full_like(out["t"], float(lapse_rate))
            out["t_lapse_rate"].attrs = {"standard_name": "air_temperature_lapse_rate", "units": "C/m"}
            provenance.notes.append(f"t_lapse_rate: constant {lapse_rate} K/m given to the writer")
        else:
            provenance.notes.append("No t_lapse_rate written: Dist_tlapse needs it (use t_no_lapse or pass lapse_rate)")
    if "rlds" not in ds:
        provenance.notes.append("No Qli: CHM must parameterize incoming longwave itself (e.g. Sicart_ilwr)")
    else:
        provenance.notes.append(
            "Qli is read only by CHM's Longwave_from_obs (adds its own altitude correction, 2.8 W m-2 per "
            "100 m, Marty et al. 2002, doi:10.1007/s007040200019) or lw_no_lapse; with Sicart_ilwr it is ignored")

    z = ds["orog"].broadcast_like(ds["tas"]).transpose("time", "lat", "lon")
    out["z"] = z.copy()
    out["z"].attrs = {"standard_name": "geopotential_height", "units": "m"}

    out = out.rename({"lat": "latitude", "lon": "longitude"})
    out["latitude"].attrs = {"standard_name": "latitude", "units": "degrees_north"}
    out["longitude"].attrs = {"standard_name": "longitude", "units": "degrees_east"}
    out["time"].attrs = {"standard_name": "time"}
    wid = new_write_id()
    out.attrs = {"Conventions": "CF-1.7", "title": "CHM forcing (forkairos)",
                 "product": ds.attrs.get("product", ""), WRITE_ID_ATTR: wid}

    for v in out.data_vars:
        if not str(out[v].attrs.get("units", "")).isascii():
            raise ValueError(f"{v}: non-ASCII units make CHM 1.5 fail")
    path = Path(path)
    encoding = {v: {"dtype": dtype, "zlib": True, "complevel": 4} for v in out.data_vars}
    encoding["time"] = {"calendar": "proleptic_gregorian", "units": "hours since 1970-01-01 00:00:00"}
    with atomic_target(path) as tmp:
        out.to_netcdf(tmp, encoding=encoding, unlimited_dims=["time"])
    provenance.config = {**provenance.config, "writer": {"format": "chm-1.5-cf", "dtype": dtype,
                                                         "variables": {k: v[0] for k, v in VARS.items() if k in ds}}}
    provenance.write(path, write_id=wid)
    return path
