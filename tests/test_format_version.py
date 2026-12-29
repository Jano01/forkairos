"""F03: files of another format version are refused, or migrated only when provable."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import io, schema, validate
from forkairos.scaling import ScalingOptions, Target, downscale
from forkairos.units import relative_humidity_mixed_to_water

REAL_V1 = Path(__file__).resolve().parents[1] / "outputs" / "era5_D011_2020-07.nc"


def v1_file(tmp_path, intermediate, adapter="era5", notes=(), scaling=(), levels=True, spec=None,
            drop=None, name="old.nc"):
    """A format-1 file as forkairos wrote it before 29-dic-2026: stamps 00:00..23:00."""
    ds = intermediate.copy()
    if levels:
        plev = np.array([70000.0, 50000.0])
        sh = (ds.sizes["time"], 2, ds.sizes["lat"], ds.sizes["lon"])
        ds["ta"] = (("time", "plev", "lat", "lon"), np.broadcast_to(np.array([260.0, 245.0])[None, :, None, None], sh).copy())
        ds["hur"] = (("time", "plev", "lat", "lon"), np.full(sh, 90.0))
        ds["zg"] = (("time", "plev", "lat", "lon"), np.broadcast_to(np.array([3000.0, 5600.0])[None, :, None, None], sh).copy())
        ds = ds.assign_coords(plev=plev)
    if drop is not None:
        ds = ds.drop_isel(time=drop)
    ds = schema.finalize(ds, product="old")
    ds.attrs["forkairos_format"] = "1"
    path = tmp_path / name
    ds.to_netcdf(path)
    from forkairos.provenance import md5
    prov = {"product": "old", "config": {"adapter": adapter, **({"spec": spec} if spec else {})},
            "scaling": list(scaling), "notes": list(notes),
            "output": {"path": str(path), "md5": md5(path)}}      # as the real format-1 records
    Path(str(path) + ".json").write_text(json.dumps(prov), encoding="utf-8")
    return path


def test_v1_is_refused_everywhere(tmp_path, intermediate):
    path = v1_file(tmp_path, intermediate)
    with pytest.raises(schema.IncompatibleFormat, match="forkairos_format '1'"):
        io.open_intermediate(path)
    ds = xr.open_dataset(path)
    assert any("forkairos_format '1'" in e.message for e in validate(ds).errors)
    with pytest.raises(schema.IncompatibleFormat):
        downscale(ds, Target.from_points([-33.70], [-70.20], [3000.0]), ScalingOptions())


def test_migration_converts_ecmwf_hur_and_keeps_whole_days_only(tmp_path, intermediate):
    path = v1_file(tmp_path, intermediate)              # 2020-07-01 00:00 .. 07-02 23:00
    out = io.migrate_v1(path, tmp_path / "new.nc")
    ds = io.open_intermediate(out)
    t = pd.DatetimeIndex(ds["time"].values)
    assert len(t) == 24 and t[0] == pd.Timestamp("2020-07-01 01:00") and t[-1] == pd.Timestamp("2020-07-02")
    assert ds.attrs["forkairos_migrated_from"] == "1" and not validate(ds).errors
    expected = relative_humidity_mixed_to_water(xr.DataArray(90.0), xr.DataArray(245.0))
    assert float(ds["hur"].isel(plev=1).max()) == pytest.approx(float(expected), rel=1e-5)
    notes = json.loads(Path(str(out) + ".json").read_text(encoding="utf-8"))["notes"]
    assert any("mixed phase" in n for n in notes) and any("none added" in n for n in notes)


def test_hur_already_on_water_is_not_converted_again(tmp_path, intermediate):
    path = v1_file(tmp_path, intermediate, notes=["hur converted from ECMWF's mixed-phase relative humidity ..."])
    ds = io.open_intermediate(io.migrate_v1(path, tmp_path / "new.nc"))
    assert float(ds["hur"].max()) == pytest.approx(90.0)


@pytest.mark.parametrize("kw,match", [
    ({"adapter": "open_meteo"}, "is not established"),
    ({"scaling": [{"variable": "tas", "method": "lapse_rate"}]}, "scaled with methods"),
    ({"adapter": "local", "levels": False, "spec": {"accumulation_label": "start"},
      "notes": ["Accumulated variables shifted to end-of-interval time stamps"]}, "wrong way"),
    ({"drop": [30]}, "incomplete days"),
])
def test_migration_refuses_what_cannot_be_established(tmp_path, intermediate, kw, match):
    path = v1_file(tmp_path, intermediate.isel(time=slice(0, 48)).pipe(
        lambda d: xr.concat([d, d.assign_coords(time=d["time"].values + np.timedelta64(48, "h"))], "time")), **kw)
    with pytest.raises(schema.IncompatibleFormat, match=match):
        io.migrate_v1(path, tmp_path / "new.nc")


def test_migration_needs_the_provenance(tmp_path, intermediate):
    path = v1_file(tmp_path, intermediate)
    Path(str(path) + ".json").unlink()
    with pytest.raises(schema.IncompatibleFormat, match="no provenance"):
        io.migrate_v1(path, tmp_path / "new.nc")


@pytest.mark.skipif(not REAL_V1.exists(), reason="format-1 ERA5 output not on this machine")
def test_real_v1_era5_output_migrates(tmp_path):
    out = io.migrate_v1(REAL_V1, tmp_path / "era5_v2.nc")
    ds = io.open_intermediate(out)
    assert not validate(ds).errors
    t = pd.DatetimeIndex(ds["time"].values)
    assert t[0].hour == 1 and t[-1].hour == 0 and len(t) % 24 == 0
