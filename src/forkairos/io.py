"""Write the intermediate format to NetCDF, with its provenance record."""
from __future__ import annotations

from pathlib import Path

import xarray as xr

from forkairos import schema
from forkairos.provenance import Provenance


def write_intermediate(ds: xr.Dataset, path: str | Path, provenance: Provenance,
                       require: tuple[str, ...] = (), allow_errors: bool = False) -> Path:
    """Validate, write ``path`` (float32, compressed, unlimited time) and ``path.json``.

    Refuses to write an invalid dataset unless ``allow_errors``; the validation
    report goes into the provenance either way.
    """
    report = schema.validate(ds, require=require)
    provenance.notes.extend(f"validation: {i}" for i in report.issues)
    if not allow_errors:
        report.raise_if_errors()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    encoding = {v: {"dtype": "float32", "zlib": True, "complevel": 4} for v in ds.data_vars}
    encoding["time"] = {"units": "hours since 1970-01-01 00:00:00", "calendar": "proleptic_gregorian"}
    ds.to_netcdf(path, encoding=encoding, unlimited_dims=["time"])
    provenance.write(path)
    return path
