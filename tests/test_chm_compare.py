"""verification/chm_compare.py decides equivalence for CHM 1.5.4 (review of 29-dic-2026, finding 1).

The reference here is built as SnowDA7's tools/forzante/preparar_forzante_cf.py builds the CF
forcing CHM ran with (renames, standard_name, press label, ASCII degree; no value changed),
written again here so that the test does not depend on SnowDA7.
"""
import sys
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "verification"))
from chm_compare import chm_unit_effect, compare  # noqa: E402

from forkairos.adapters import local  # noqa: E402
from forkairos.writers import chm  # noqa: E402
from test_adapter_local import chm14_file  # noqa: E402

STD = {"t": "air_temperature", "t_lapse_rate": "air_temperature_lapse_rate", "rh": "relative_humidity",
       "p": "precipitation_amount", "u": "wind_speed", "vw_dir": "wind_from_direction",
       "press": "surface_air_pressure", "Qsi": "surface_downwelling_shortwave_flux", "z": "geopotential_height"}


def snowda7_cf(src, out, change=None):
    ds = xr.open_dataset(src).load()
    ds = ds.rename({"datetime": "time", "HGT_P0_L1_GST": "z"})
    lat, lon = ds["gridlat_0"].values[:, 0], ds["gridlon_0"].values[0, :]
    ds = ds.drop_vars(["gridlat_0", "gridlon_0", "ygrid_0", "xgrid_0"]).rename_dims(
        {"ygrid_0": "latitude", "xgrid_0": "longitude"})
    ds = ds.assign_coords(latitude=("latitude", lat, {"standard_name": "latitude", "units": "degrees_north"}),
                          longitude=("longitude", lon, {"standard_name": "longitude", "units": "degrees_east"}))
    ds["press"].attrs["units"] = "Pa"
    ds["vw_dir"].attrs["units"] = "degree"
    for v, sn in STD.items():
        ds[v].attrs["standard_name"] = sn
    ds["time"].attrs["standard_name"] = "time"
    if change:
        ds = change(ds)
    ds.to_netcdf(out, unlimited_dims=["time"], encoding={"time": {"calendar": "proleptic_gregorian"}})
    return out


@pytest.fixture
def pair(tmp_path):
    src = chm14_file(tmp_path / "orig.nc")
    f = local.fetch(src, "hres_mbcn_courard")
    cand = chm.write(f.ds, tmp_path / "forkairos_chm.nc", f.provenance, undefined_direction="persist")
    return src, cand, tmp_path


def test_equivalent_with_the_qsi_label_noted(pair):
    src, cand, tmp = pair
    r = compare(str(cand), str(snowda7_cf(src, tmp / "ref.nc")))
    assert r["equivalent_for_chm_1_5_4"], {k: v for k, v in r["checks"].items() if not v["ok"]}
    q = r["info"]["variables"]["Qsi"]
    assert q["units"] == ["W m-2", "Wm-2"] and q["unit_strings_differ"]   # reported, not used by CHM


@pytest.mark.parametrize("change, failing", [
    (lambda d: d.assign(t=d.t.assign_attrs(units="K")), "t: same unit effect in CHM"),
    (lambda d: d.assign(p=d.p.assign_attrs(units="m")), "p: same unit effect in CHM"),
    (lambda d: d.assign(rh=d.rh.copy(data=d.rh.values * (1 + 1e-6))), "rh: same values"),
    (lambda d: d.assign(t_lapse_rate=d.t_lapse_rate.copy(data=d.t_lapse_rate.values * 0 + 0.0065)),
     "t_lapse_rate: same values"),
    (lambda d: d.assign(u=d.u.where(d.u < 8)), "U_R: same missing values"),
    (lambda d: d.assign_coords(time=(d.time + np.timedelta64(1, "h")).assign_attrs(d.time.attrs)),
     "same time stamps"),
    (lambda d: d.drop_vars("Qsi"), "same variables seen by CHM"),
    (lambda d: d.assign(Q2=d.Qsi), "no duplicated standard_name"),
    (lambda d: d.assign_coords(latitude=d.latitude + 1e-4), "same latitude"),
])
def test_each_difference_that_matters_to_chm_fails(pair, change, failing):
    src, cand, tmp = pair
    r = compare(str(cand), str(snowda7_cf(src, tmp / "ref.nc", change)))
    assert not r["equivalent_for_chm_1_5_4"]
    assert any(k.startswith(failing) and not v["ok"] for k, v in r["checks"].items()), r["checks"]


def test_reference_must_cover_the_period(pair):
    src, cand, tmp = pair
    r = compare(str(cand), str(snowda7_cf(src, tmp / "ref.nc", lambda d: d.isel(time=slice(30, None)))))
    assert not r["checks"]["reference covers the candidate period"]["ok"]


def test_unit_effects_follow_chm_source():
    assert chm_unit_effect("precipitation_amount", "m") == "x1000"
    assert chm_unit_effect("precipitation_amount", "mm/hr") == "as is"
    assert chm_unit_effect("surface_downwelling_shortwave_flux", "W m-2") == \
        chm_unit_effect("surface_downwelling_shortwave_flux", "Wm-2") == "as is"
