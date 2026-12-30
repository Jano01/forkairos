"""Read and write the intermediate format (NetCDF with its provenance record)."""
from __future__ import annotations

import json
import os
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from forkairos import provenance as _prov
from forkairos import schema
from forkairos.provenance import Provenance


@contextmanager
def atomic_target(path: str | Path):
    """Yield ``<path>.part`` to write into; on success it replaces ``path``, on any error it
    is removed. An interrupted write never leaves a truncated file under the final name."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    try:
        yield tmp
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)

# adapters whose pressure-level hur was ECMWF's mixed phase before format 2 (IFS convention:
# CDS "r", ECMWF Open Data "r", ARCO derived with the IFS saturation)
_MIXED_PHASE_ADAPTERS = ("era5", "era5_arco", "ecmwf_open")


def open_intermediate(path: str | Path, check_provenance: bool = True) -> xr.Dataset:
    """Open an intermediate file of the current format; any other version is refused
    (:class:`forkairos.schema.IncompatibleFormat`), never reinterpreted. A file whose
    provenance record is missing or belongs to another write is refused too
    (:class:`forkairos.provenance.ProvenanceMismatch`), unless ``check_provenance=False``
    (for example, an intermediate file copied without its ``.json``: the provenance is then
    unknown, and what is built from it says so)."""
    ds = xr.open_dataset(path)
    if (fp := schema.format_problem(ds)) is not None:
        ds.close()
        raise schema.IncompatibleFormat(f"{Path(path).name}: {fp}")
    if check_provenance and (problems := _prov.check(path)):
        ds.close()
        raise _prov.ProvenanceMismatch("; ".join(problems) + ". Regenerate the file, or open it with "
                                       "check_provenance=False if its origin is known otherwise")
    return schema.cf_decode(ds)


def migrate_v1(path: str | Path, out: str | Path) -> Path:
    """Convert a format-1 file to format 2 only where its provenance (``path.json``)
    establishes the original conventions; otherwise raise, recommending to regenerate it.

    - Scaled files (provenance with scaling decisions) are refused: their values came from
      methods that changed, not only from conventions.
    - Local files with start-labelled accumulations processed by the old, wrong shift are
      refused.
    - ``hur`` (pressure levels): already over water if the provenance says it was converted;
      converted from the mixed phase if the adapter is an ECMWF one; refused otherwise
      (Open-Meteo, local files: convention unknown).
    - Time: only whole days of end-labelled intervals already in the file are kept (nothing
      is invented); a gap inside them is refused.
    Writes ``out`` (never over ``path``) and ``out.json`` with the migration noted."""
    from forkairos.adapters.base import coverage_problems
    from forkairos.units import relative_humidity_mixed_to_water

    path, out = Path(path), Path(out)
    if out.resolve() == path.resolve():
        raise ValueError("migrate_v1 writes a new file; give another output path")
    meta = Path(str(path) + ".json")
    if not meta.exists():
        raise schema.IncompatibleFormat(f"{path.name}: no provenance record ({meta.name}); the conventions "
                                        "cannot be established. Regenerate it from its source product")
    if problems := _prov.check(path):
        raise _prov.ProvenanceMismatch("; ".join(problems) + ": the record cannot establish the conventions "
                                       "of this file. Regenerate it from its source product")
    prov = json.loads(meta.read_text(encoding="utf-8"))
    ds = xr.open_dataset(path).load()
    if str(ds.attrs.get("forkairos_format")) != "1":
        raise ValueError(f"{path.name} is not a format-1 file (forkairos_format "
                         f"{ds.attrs.get('forkairos_format')!r})")
    notes = list(prov.get("notes", []))
    cfg = prov.get("config", {})
    adapter = cfg.get("adapter")
    refuse = lambda why: schema.IncompatibleFormat(f"{path.name}: {why}. Regenerate it from its source product")
    if prov.get("scaling"):
        raise refuse("it was scaled with methods that changed since (sky view factor, shortwave geometry, "
                     "humidity from levels), not only conventions")
    spec = cfg.get("spec") or {}
    if adapter == "local" and spec.get("accumulation_label") == "start" and \
            any("shifted to end-of-interval" in n for n in notes):
        raise refuse("its start-labelled accumulations were shifted the wrong way by the old local adapter")
    done = []
    if "hur" in ds:
        if any("mixed-phase" in n for n in notes):
            done.append("hur already over liquid water (provenance)")
        elif adapter in _MIXED_PHASE_ADAPTERS:
            if "ta" not in ds:
                raise refuse("hur needs ta to be converted from the mixed phase")
            ds["hur"] = relative_humidity_mixed_to_water(ds["hur"], ds["ta"]).assign_attrs(ds["hur"].attrs)
            done.append(f"hur converted from ECMWF's mixed phase to over liquid water (adapter {adapter})")
        else:
            raise refuse(f"the convention of its pressure-level hur (adapter {adapter!r}) is not established")

    t = pd.DatetimeIndex(ds["time"].values)
    if len(t) < 2:
        raise refuse("fewer than 2 time steps")
    step = pd.Series(t[1:] - t[:-1]).mode().iloc[0]
    per_day = int(pd.Timedelta("1D") / step)
    if pd.Timedelta("1D") % step:
        raise refuse(f"time step {step} does not divide a day")
    start_of = (t - step).floor("D")                       # day each interval belongs to
    counts = pd.Series(1, index=start_of).groupby(level=0).sum()
    whole = counts[counts == per_day].index
    if len(whole) == 0:
        raise refuse("no whole day of end-labelled intervals in the file")
    days = pd.date_range(whole[0], whole[-1], freq="D")
    if len(days) != len(whole):
        raise refuse(f"incomplete days inside the period {whole[0].date()}..{whole[-1].date()}")
    expected = pd.date_range(days[0] + step, days[-1] + pd.Timedelta("1D"), freq=step)
    keep = t.isin(expected)
    dropped = int((~keep).sum())
    ds = ds.isel(time=np.where(keep)[0])
    if coverage_problems(ds["time"].values, expected):
        raise refuse("its time stamps are not on the end-labelled grid of whole days")
    done.append(f"kept the whole days {days[0].date()}..{days[-1].date()} ({len(expected)} stamps); "
                f"{dropped} stamp(s) outside whole days dropped, none added")
    ds.attrs.update(forkairos_format=schema.FORMAT_VERSION, forkairos_migrated_from="1",
                    time_coverage_start=days[0].isoformat(),
                    time_coverage_end=(days[-1] + pd.Timedelta("1D")).isoformat(),
                    time_coverage_resolution=f"PT{int(step.total_seconds() // 3600)}H"
                    if step.total_seconds() % 3600 == 0 else f"PT{int(step.total_seconds())}S")
    new = Provenance(product=prov.get("product", ds.attrs.get("product", "")))
    new.add_input(path=path)
    new.config = {"migrated_from": str(path), "original_provenance": prov}
    new.notes = [f"Migrated from format 1: {d}" for d in done]
    return write_intermediate(ds, out, new)


def write_intermediate(ds: xr.Dataset, path: str | Path, provenance: Provenance,
                       require: tuple[str, ...] = (), allow_errors: bool = False,
                       humidity: str = "error") -> Path:
    """Validate, write ``path`` (float32, compressed, unlimited time) and ``path.json``.

    Refuses to write an invalid dataset unless ``allow_errors``; the validation
    report goes into the provenance either way. ``humidity="clip"`` or ``"preserve"`` accepts
    ``hurs`` above 105 % (written unchanged, with a warning): see :mod:`forkairos.humidity`.
    """
    from forkairos.humidity import check_policy
    check_policy(humidity)
    report = schema.validate(ds, require=require, humidity=humidity)
    if humidity != "error":
        provenance.config["humidity_policy_intermediate"] = humidity
    provenance.notes.extend(f"validation: {i}" for i in report.issues)
    if not allow_errors:
        report.raise_if_errors()
    path = Path(path)
    wid = _prov.new_write_id()
    enc = schema.cf_encode(ds)
    enc.attrs[_prov.WRITE_ID_ATTR] = wid
    with atomic_target(path) as tmp:
        _write_encoded(enc, tmp)
    provenance.write(path, write_id=wid)
    return path


TIME_ENCODING = {"units": "hours since 1970-01-01 00:00:00", "calendar": "proleptic_gregorian"}


def _write_encoded(ds: xr.Dataset, path: Path) -> None:
    # double, not int64: a valid type in every CF version and for every checker (exact for
    # whole hours)
    time_enc = {**TIME_ENCODING, "dtype": "float64"}
    encoding = {v: {"dtype": "float32", "zlib": True, "complevel": 4} for v in ds.data_vars
                if v not in schema.CF_AUX}
    if "time" in ds.coords:
        encoding["time"] = time_enc
    if "time_bnds" in ds:
        encoding["time_bnds"] = {**time_enc, "_FillValue": None}
    for v in ("lat_bnds", "lon_bnds", "height_2m", "height_10m"):
        if v in ds:
            encoding[v] = {"_FillValue": None}
    ds.to_netcdf(path, encoding=encoding, unlimited_dims=["time"] if "time" in ds.dims else None)


class IncrementalWriter:
    """Write an intermediate file chunk by chunk along time (for
    :func:`forkairos.scaling.downscale_to_file`); the file is the one
    :func:`write_intermediate` would write from the concatenated chunks.

    The first chunk creates ``<path>.part`` (unlimited time); the next ones are appended
    to every time-dependent variable, and must have the same variables, the same other
    coordinates and the same attributes. Each chunk is validated before it is written
    (without the period check, which belongs to the whole: ``time_coverage_*`` describe
    the full period); its issues go into the provenance labelled with the chunk's stamps,
    since their counts refer to the chunk (:func:`write_intermediate` gives one line per
    issue for the whole file instead). :meth:`commit` renames the file and writes the provenance; leaving
    the ``with`` block without it, or with an error, removes the partial file.
    """

    def __init__(self, path: str | Path, step=None, allow_errors: bool = False):
        self.path = Path(path)
        self.tmp = self.path.with_name(self.path.name + ".part")
        self.step, self.allow_errors = step, allow_errors
        self.issues: list[str] = []
        self.n_time = 0
        self._last_time = None
        self._done = False
        self.write_id = _prov.new_write_id()

    def __enter__(self) -> "IncrementalWriter":
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.tmp.unlink(missing_ok=True)
        return self

    def __exit__(self, *exc) -> None:
        if not self._done:
            self.tmp.unlink(missing_ok=True)

    def append(self, ds: xr.Dataset, require: tuple[str, ...] = ()) -> None:
        import netCDF4

        check = ds.copy()
        check.attrs = {k: v for k, v in ds.attrs.items() if k not in schema.COVERAGE_ATTRS}
        report = schema.validate(check, require=require)
        t = pd.DatetimeIndex(ds["time"].values)
        # counts and fractions refer to the chunk: say which one
        self.issues += [f"{t[0]:%Y-%m-%d %H:%M}..{t[-1]:%Y-%m-%d %H:%M}: {i}" for i in report.issues]
        if not self.allow_errors:
            report.raise_if_errors()
        if self._last_time is not None and t[0] <= self._last_time:
            raise ValueError(f"chunk starting {t[0]} does not follow the previous one ({self._last_time})")
        enc = schema.cf_encode(ds, step=self.step)
        enc.attrs[_prov.WRITE_ID_ATTR] = self.write_id
        if self.n_time == 0:
            _write_encoded(enc, self.tmp)
        else:
            with netCDF4.Dataset(self.tmp, "a") as nc:
                n, k = self.n_time, len(t)
                missing = [v for v in enc.variables if "time" in enc[v].dims and v not in nc.variables]
                if missing:
                    raise ValueError(f"chunk has variables the file does not: {missing}")
                for v in enc.variables:
                    if "time" not in enc[v].dims:
                        continue
                    var = nc[v]
                    da = enc[v].transpose(*var.dimensions)
                    vals = da.values
                    if np.issubdtype(vals.dtype, np.datetime64):
                        vals = netCDF4.date2num(pd.DatetimeIndex(vals.ravel()).to_pydatetime(),
                                                TIME_ENCODING["units"], TIME_ENCODING["calendar"]).reshape(vals.shape)
                    var[n:n + k, ...] = vals
        self.n_time += len(t)
        self._last_time = t[-1]

    def commit(self, provenance: Provenance) -> Path:
        if self.n_time == 0:
            raise ValueError("nothing was written")
        provenance.notes.extend(f"validation: {i}" for i in self.issues)
        os.replace(self.tmp, self.path)
        self._done = True
        provenance.write(self.path, write_id=self.write_id)
        return self.path
