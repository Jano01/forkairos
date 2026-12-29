"""F12: incremental writing of the scaled output; the same file as downscale + write_intermediate."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import io, schema
from forkairos.provenance import Provenance
from forkairos.scaling import ScalingOptions, Target, downscale, downscale_to_file

from test_cf import _with_period
from test_scaling import north_plane_dem, source  # noqa: F401  (fixture)


def _same(a: xr.Dataset, b: xr.Dataset):
    assert set(a.variables) == set(b.variables) and dict(a.sizes) == dict(b.sizes)
    for v in a.variables:
        if a[v].dtype.kind in "fc":
            np.testing.assert_array_equal(a[v].values, b[v].values)
        else:
            assert (a[v].values == b[v].values).all(), v
        assert a[v].attrs == b[v].attrs, v
        assert a[v].dims == b[v].dims, v
    assert a.attrs == b.attrs


def _src(days=3):
    ds = _with_period(source(times=24 * days, orog=3500.0)).assign_attrs({schema.HEIGHTS_ATTR: "2 10"})
    return ds.assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])


@pytest.mark.parametrize("kind", ["grid", "points"])
def test_incremental_file_equals_the_whole_one(kind, north_plane_dem, tmp_path):
    if kind == "grid":
        tg = Target.from_dem(str(north_plane_dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
    else:
        tg = Target.from_points([-33.57, -33.55], [-70.05, -70.04], [3800.0, 3300.0], names=["a", "b"])
    opts = ScalingOptions(ratio_min=1.0, rlds_parameterization="crawford_duchon", chunk_days=1)
    whole, prov_w = downscale(_src(), tg, opts)
    io.write_intermediate(whole, tmp_path / "whole.nc", prov_w)
    path, prov_i = downscale_to_file(_src(), tg, tmp_path / "inc.nc", opts)
    a = xr.open_dataset(tmp_path / "whole.nc", decode_coords=False).load()
    b = xr.open_dataset(path, decode_coords=False).load()
    # each write has its own identifier (pairs the file with its record); all else is the same
    wa, wb = a.attrs.pop("forkairos_write_id"), b.attrs.pop("forkairos_write_id")
    assert wa != wb
    _same(a, b)                                           # raw files, CF metadata included
    _same(io.open_intermediate(tmp_path / "whole.nc").load(), io.open_intermediate(path).load())
    assert [d.parameters for d in prov_i.scaling] == [d.parameters for d in prov_w.scaling]
    assert prov_i.notes == prov_w.notes
    assert (tmp_path / "inc.nc.json").exists() and not (tmp_path / "inc.nc.part").exists()


def test_failure_leaves_no_partial_file(tmp_path, monkeypatch):
    tg = Target.from_points([-33.57], [-70.05], [3800.0])
    opts = ScalingOptions(rlds_parameterization="crawford_duchon", chunk_days=1)
    calls = {"n": 0}
    real = io.IncrementalWriter.append

    def failing(self, ds, require=()):
        calls["n"] += 1
        if calls["n"] == 2:
            raise RuntimeError("disk full")
        return real(self, ds, require)

    monkeypatch.setattr(io.IncrementalWriter, "append", failing)
    with pytest.raises(RuntimeError):
        downscale_to_file(_src(), tg, tmp_path / "x.nc", opts)
    assert not (tmp_path / "x.nc").exists() and not (tmp_path / "x.nc.part").exists()


def test_chunk_out_of_order_is_refused(tmp_path):
    ds = _src(2)
    with io.IncrementalWriter(tmp_path / "y.nc") as w:
        w.append(ds.isel(time=slice(24, 48)))
        with pytest.raises(ValueError, match="does not follow"):
            w.append(ds.isel(time=slice(0, 24)))


def test_chunk_issues_are_labelled_with_their_stamps(tmp_path):
    ds = _src(2)
    ds["sfcWindDir"] = ds["sfcWind"] * 0 + 90.0
    ds["sfcWindDir"][3, 0, 0] = np.nan                  # an undefined direction in the first day
    ds = schema.finalize(ds, "synthetic", **{k: v for k, v in ds.attrs.items() if k != "product"})
    with io.IncrementalWriter(tmp_path / "z.nc") as w:
        w.append(ds.isel(time=slice(0, 24)))
        w.append(ds.isel(time=slice(24, 48)))
        prov = Provenance(product="synthetic")
        w.commit(prov)
    assert len(w.issues) == 1 and w.issues[0].startswith("2020-07-01 01:00..2020-07-02 00:00: WARNING")
    assert prov.notes == [f"validation: {w.issues[0]}"]
