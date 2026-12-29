from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import Domain, validate
from forkairos.adapters import local

HRES = Path("C:/Users/Acer/Documents/Tesis/Forcings/forz_ECMWF_ElYeso.nc")


def chm14_file(path, varying_hgt=False):
    """Small file in the CHM 1.4 layout of HRES-MBCn (Courard)."""
    t = pd.date_range("2020-06-30", periods=72, freq="1h")
    y = np.array([-33.62, -33.57, -33.52], dtype="float32")
    x = np.array([-70.02, -69.97, -69.92, -69.87], dtype="float32")
    sh = (72, 3, 4)
    rng = np.random.default_rng(1)
    hgt = np.broadcast_to(np.linspace(3000, 4500, 12).reshape(3, 4), sh).copy()
    if varying_hgt:
        hgt[-1] += 50.0
    ds = xr.Dataset(
        {
            "t": (("datetime", "ygrid_0", "xgrid_0"), rng.normal(-5, 3, sh), {"units": "C"}),
            "rh": (("datetime", "ygrid_0", "xgrid_0"), rng.uniform(20, 90, sh), {"units": "%"}),
            "p": (("datetime", "ygrid_0", "xgrid_0"), rng.exponential(0.3, sh), {"units": "mm/hr"}),
            "u": (("datetime", "ygrid_0", "xgrid_0"), rng.gamma(2, 2, sh), {"units": "m/s"}),
            "vw_dir": (("datetime", "ygrid_0", "xgrid_0"), rng.uniform(0, 359, sh), {"units": "deg"}),
            "press": (("datetime", "ygrid_0", "xgrid_0"), rng.uniform(60000, 65000, sh), {"units": "hPa"}),
            "Qsi": (("datetime", "ygrid_0", "xgrid_0"), rng.uniform(0, 800, sh), {"units": "Wm-2"}),
            "t_lapse_rate": (("datetime", "ygrid_0", "xgrid_0"), np.full(sh, 0.0063), {"units": "C/m"}),
            "HGT_P0_L1_GST": (("datetime", "ygrid_0", "xgrid_0"), hgt, {"units": "m"}),
            "gridlat_0": (("ygrid_0", "xgrid_0"), np.broadcast_to(y[:, None], (3, 4)).astype("float64")),
            "gridlon_0": (("ygrid_0", "xgrid_0"), np.broadcast_to(x[None, :], (3, 4)).astype("float64")),
        },
        coords={"datetime": t, "ygrid_0": y, "xgrid_0": x},
    )
    ds.to_netcdf(path)
    return path


def test_builtin_spec_reads_chm14_layout(tmp_path):
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    ds = f.ds
    assert set(ds.dims) == {"time", "lat", "lon"}
    assert ds["tas"].dims == ("time", "lat", "lon")
    assert ds["orog"].dims == ("lat", "lon")
    # derived from speed and direction / temperature and humidity
    for v in ("uas", "vas", "tdps"):
        assert v in ds
    rep = validate(ds)
    assert rep.ok, str(rep)


def test_pressure_label_is_ignored(tmp_path):
    """H-17: values in Pa labelled hPa must not be multiplied by 100."""
    path = chm14_file(tmp_path / "f.nc")
    raw = xr.open_dataset(path)
    f = local.fetch(path, "hres_mbcn_courard")
    assert float(f.ds["ps"].max()) == pytest.approx(float(raw["press"].max()))
    assert any("H-17" in n for n in f.provenance.notes)


def test_units_converted(tmp_path):
    path = chm14_file(tmp_path / "f.nc")
    raw = xr.open_dataset(path)
    ds = local.fetch(path, "hres_mbcn_courard").ds
    assert float(ds["tas"].isel(time=0, lat=0, lon=0)) == pytest.approx(
        float(raw["t"].isel(datetime=0, ygrid_0=0, xgrid_0=0)) + 273.15)
    assert float(ds["pr"].max()) == pytest.approx(float(raw["p"].max()) / 3600)


def test_time_window_and_domain(tmp_path):
    path = chm14_file(tmp_path / "f.nc")
    d = Domain.from_bbox((-69.96, -33.58, -69.93, -33.56))
    ds = local.fetch(path, "hres_mbcn_courard", d, "2020-07-01", "2020-07-01", pad_cells=0).ds
    assert ds.sizes["time"] == 24
    # smaller than one cell: keeps the cells it overlaps (lon -69.96..-69.93 spans two)
    assert ds["lat"].values.round(2).tolist() == [-33.57]
    assert ds["lon"].values.round(2).tolist() == [-69.97, -69.92]


def test_domain_outside_product_fails(tmp_path):
    path = chm14_file(tmp_path / "f.nc")
    with pytest.raises(ValueError, match="No grid cell"):
        local.fetch(path, "hres_mbcn_courard", Domain.from_bbox((-72, -40, -71.9, -39.9)), pad_cells=0)


def test_time_varying_altitude_fails(tmp_path):
    with pytest.raises(ValueError, match="varies in time"):
        local.fetch(chm14_file(tmp_path / "f.nc", varying_hgt=True), "hres_mbcn_courard")


def test_provenance_has_checksum_and_spec(tmp_path):
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    assert len(f.provenance.inputs[0]["md5"]) == 32
    assert f.provenance.config["spec"]["orog"] == "HGT_P0_L1_GST"


def test_accumulation_needs_interval(tmp_path):
    spec = {"product": "x", "dims": {"time": "datetime", "lat": "ygrid_0", "lon": "xgrid_0"},
            "variables": {"pr": {"source": "p", "units": "mm"}}}
    with pytest.raises(ValueError, match="interval_s"):
        local.fetch(chm14_file(tmp_path / "f.nc"), spec)


@pytest.mark.skipif(not HRES.exists(), reason="HRES-MBCn file not on this machine")
def test_real_hres_mbcn_headwaters():
    """D-011 of SPTC: the headwaters box, one week of July 2020."""
    d = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
    ds = local.fetch(HRES, "hres_mbcn_courard", d, "2020-07-01", "2020-07-07").ds
    assert ds.sizes["time"] == 168
    rep = validate(ds, require=("tas", "hurs", "pr", "rsds", "sfcWind", "ps"))
    assert rep.ok, str(rep)
    assert 1000 < float(ds["orog"].min()) < float(ds["orog"].max()) < 5500


def test_small_negative_flux_is_noise_large_is_error(tmp_path):
    path = chm14_file(tmp_path / "f.nc")
    raw = xr.open_dataset(path).load()
    raw.close()
    raw["Qsi"][0, 0, 0] = -0.1      # noise, as in HRES-MBCn
    raw["Qsi"][1, 0, 0] = -50.0     # not noise
    raw.to_netcdf(tmp_path / "g.nc")
    f = local.fetch(tmp_path / "g.nc", "hres_mbcn_courard")
    assert float(f.ds["rsds"][0, 0, 0]) == 0.0
    assert any("rsds: 1 values" in n for n in f.provenance.notes)
    assert any(i.variable == "rsds" for i in validate(f.ds).errors)


def test_start_labelled_accumulations_move_one_step_later(tmp_path):
    """A start-labelled flux stamped 00:00 covers 00-01: it must end up stamped 01:00."""
    path = chm14_file(tmp_path / "f.nc")
    raw = xr.open_dataset(path)
    spec = {**local.LocalSpec.load("hres_mbcn_courard").__dict__}
    spec["accumulation_label"] = "start"
    spec = local.LocalSpec(**spec)
    f = local.fetch(path, spec, start="2020-07-01", end="2020-07-01")
    t = pd.DatetimeIndex(f.ds["time"].values)
    assert t[0] == pd.Timestamp("2020-07-01 01:00") and t[-1] == pd.Timestamp("2020-07-02 00:00")
    # precipitation stamped 01:00 is the raw value stamped 00:00 (mm/h -> kg m-2 s-1)
    raw_p = raw["p"].sel(datetime="2020-07-01 00:00").values / 3600.0
    np.testing.assert_allclose(f.ds["pr"].sel(time="2020-07-01 01:00").values, raw_p.astype("float64"),
                               rtol=1e-6)
    # an instantaneous variable is not moved
    np.testing.assert_allclose(f.ds["tas"].sel(time="2020-07-01 01:00").values,
                               raw["t"].sel(datetime="2020-07-01 01:00").values + 273.15, rtol=1e-6)


def test_dates_select_whole_days_of_intervals(tmp_path):
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard", start="2020-07-01", end="2020-07-01")
    t = pd.DatetimeIndex(f.ds["time"].values)
    assert len(t) == 24 and t[0] == pd.Timestamp("2020-07-01 01:00") and t[-1] == pd.Timestamp("2020-07-02 00:00")


def test_unit_mismatch_with_the_spec_is_noted(tmp_path):
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    assert any("press" in n and "'hPa'" in n and "'Pa'" in n for n in f.provenance.notes)
