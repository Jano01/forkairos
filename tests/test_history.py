"""F07: per-variable processing history; repeated corrections are refused, complementary ones not."""
import pytest
import xarray as xr

from forkairos import io, schema
from forkairos.adapters import local
from forkairos.adapters.base import complete_derived
from forkairos.provenance import Provenance
from forkairos.scaling import ScalingOptions, Target, downscale
from forkairos.writers import chm

from test_adapter_local import chm14_file
from test_scaling import source

POINT = Target.from_points([-33.57], [-69.97], [3800.0])


def hres(tmp_path, **kw):
    return local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard", start="2020-07-01", end="2020-07-01", **kw)


def test_local_spec_declares_external_bias_correction(tmp_path):
    ds = hres(tmp_path).ds
    assert schema.history(ds["tas"]) == ["native", "bias_corrected_external: MBCn against CR2MET v2.5, "
                                                   "calibrated 2013-2020 (H-25)"]
    assert schema.history(ds["rsds"]) == ["native"]
    assert schema.history(ds["tdps"])[0].startswith("derived")


def test_bias_corrected_variables_can_still_be_scaled_by_elevation(tmp_path):
    f = hres(tmp_path)
    out, _ = downscale(f.ds, POINT, ScalingOptions(rlds_parameterization="crawford_duchon"))
    h = schema.history(out["tas"])
    assert h[:2] == schema.history(f.ds["tas"])                     # earlier steps kept, in order
    assert h[2].startswith("horizontal_interpolation") and h[3].startswith("elevation")
    assert schema.history(out["tdps"])[0].startswith("derived")    # recomputed at the target


def test_scaling_twice_is_refused_unless_asked(tmp_path):
    f = hres(tmp_path)
    opts = ScalingOptions(rlds_parameterization="crawford_duchon")
    once, _ = downscale(f.ds, POINT, opts)
    again_src = once.rename({"point": "p"}).isel(p=0, drop=True).expand_dims(lat=[-33.60, -33.50],
                                                                           lon=[-70.0, -69.9])
    again_src = again_src.transpose("time", "lat", "lon")
    higher = Target.from_points([-33.55], [-69.95], [4500.0])          # 700 m above: elevation again
    with pytest.raises(ValueError, match="already went through the correction"):
        downscale(again_src, higher, opts)
    out, prov = downscale(again_src, higher, ScalingOptions(rlds_parameterization="crawford_duchon",
                                                            allow_repeated_corrections=True))
    assert any(n.startswith("WARNING: corrections applied again") for n in prov.notes)
    assert sum(s.startswith("elevation") for s in schema.history(out["tas"])) == 2


def test_chm_refuses_variables_already_corrected(tmp_path):
    spec = local.LocalSpec.load("hres_mbcn_courard")
    spec.variables["tas"].history = ["elevation: scaled to a DEM by another tool"]
    f = local.fetch(chm14_file(tmp_path / "f.nc"), spec)
    with pytest.raises(ValueError, match="CHM applies its own altitude"):
        chm.write(f.ds, tmp_path / "a.nc", f.provenance)
    chm.write(f.ds, tmp_path / "b.nc", f.provenance, allow_corrected=True)
    assert any("already corrected variables" in n for n in f.provenance.notes)


def test_unknown_history_category_in_a_spec_fails():
    raw = {"product": "x", "dims": {"time": "t", "lat": "la", "lon": "lo"},
           "variables": {"tas": {"source": "t2", "units": "K", "history": ["downscaled: somehow"]}}}
    with pytest.raises(ValueError, match="category must be one of"):
        local.LocalSpec.load(raw)


def test_history_survives_the_file(tmp_path):
    f = hres(tmp_path)
    path = io.write_intermediate(f.ds, tmp_path / "i.nc", f.provenance)
    back = io.open_intermediate(path)
    assert schema.history(back["tas"]) == schema.history(f.ds["tas"])


def test_derived_variables_are_marked():
    d = source().drop_vars(["hurs", "sfcWind"])
    d["tdps"] = d["tas"] - 5.0
    d = complete_derived(d)
    assert schema.history(d["hurs"])[0].startswith("derived: from tas and tdps")
    assert schema.history(d["sfcWind"])[0].startswith("derived: from uas and vas")
