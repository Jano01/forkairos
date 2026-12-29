"""Step 6: TopoSCALE-type temperature and humidity from pressure levels."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import Domain, validate
from forkairos.adapters import era5
from forkairos.adapters import open_meteo as om
from forkairos.scaling import ScalingOptions, Target, downscale, methods, plan

from test_adapter_era5 import FakeCDS
from test_adapter_open_meteo import FakeSession
from test_scaling import source


GAMMA = 0.006                 # K/m of the synthetic free atmosphere
LEVELS = {700: 3000.0, 600: 4300.0, 500: 5800.0}   # hPa -> geopotential height (m)


def with_levels(ds, t0=275.0):
    """Add ta, hur, zg on three levels: T linear in height, RH = 50 + z/100."""
    plev = np.array(list(LEVELS)) * 100.0
    zg = np.array(list(LEVELS.values()))
    shape = (ds.sizes["time"], plev.size, ds.sizes["lat"], ds.sizes["lon"])
    z4 = np.broadcast_to(zg[None, :, None, None], shape)
    dims = ("time", "plev", "lat", "lon")
    ds = ds.assign_coords(plev=("plev", plev, {"standard_name": "air_pressure", "units": "Pa"}))
    ds["zg"] = (dims, z4.copy())
    ds["ta"] = (dims, t0 - GAMMA * (z4 - 3000.0))
    ds["hur"] = (dims, 50.0 + z4 / 100.0)
    ds.attrs["forkairos_hur_basis"] = "liquid water (synthetic levels)"
    return ds


def points(z):
    return Target.from_points(lat=[-33.6] * len(z), lon=[-70.1] * len(z), elevation=z)


# ----------------------------------------------------------------------------- method
def test_linear_profile_is_reproduced_and_extrapolated():
    ds = with_levels(source(times=2))
    z_t = xr.DataArray([3500.0, 5000.0, 2500.0, 6300.0], dims="point")
    f = ds[["ta", "zg"]].isel(lat=1, lon=1)
    f = f.expand_dims(point=4).transpose("time", "plev", "point")
    t, outside = methods.interpolate_in_height(f["ta"], f["zg"], z_t)
    assert np.allclose(t.values, 275.0 - GAMMA * (z_t.values - 3000.0))
    assert outside.values[0].tolist() == [False, False, True, True]


def test_unordered_levels_give_the_same_result():
    ds = with_levels(source(times=1)).isel(plev=[2, 0, 1])
    z_t = xr.DataArray([3200.0], dims="point")
    f = ds[["ta", "zg"]].isel(lat=1, lon=1).expand_dims(point=1).transpose("time", "plev", "point")
    t, _ = methods.interpolate_in_height(f["ta"], f["zg"], z_t)
    assert float(t[0, 0]) == pytest.approx(275.0 - GAMMA * 200.0)


# ----------------------------------------------------------------------------- plan / apply
def test_auto_prefers_pressure_levels_over_product_lapse_rate():
    ds = with_levels(source(lapse=0.0065))
    how = {d.variable: d for d in plan(ds, points([3000.0, 4500.0]))[0]}
    assert how["tas"].method == "pressure_levels"
    assert how["tas"].parameters["levels_hPa"] == [700.0, 600.0, 500.0]
    assert how["hurs"].method == "pressure_levels"
    assert "ta" not in how and "zg" not in how                  # levels are inputs, not outputs


def test_explicit_lapse_rate_still_wins():
    ds = with_levels(source())
    how = {d.variable: d for d in plan(ds, points([3000.0, 4500.0]), ScalingOptions(lapse_rate=0.0065))[0]}
    assert how["tas"].method == "lapse_rate" and how["hurs"].method == "constant_specific_humidity"


def test_pressure_levels_requested_without_levels_fails():
    with pytest.raises(ValueError, match="pressure_levels"):
        plan(source(), points([3000.0, 4500.0]), ScalingOptions(lapse_rate="pressure_levels"))


def test_downscale_with_levels():
    ds = with_levels(source())
    z = [3000.0, 4500.0, 6500.0]
    out, prov = downscale(ds, points(z), ScalingOptions(extrapolation_policy="warn"))   # keeps the 700 m
    expected = 275.0 - GAMMA * (np.array(z) - 3000.0)
    assert np.allclose(out["tas"].isel(time=0).values, expected)
    # humidity: the vapour pressure of the levels, interpolated as its log, over the target saturation
    from forkairos.units import saturation_vapour_pressure as es
    zl = np.array(list(LEVELS.values()))
    tl = 275.0 - GAMMA * (zl - 3000.0)
    le = np.log((50 + zl / 100) / 100 * es(tl))
    zz = np.array(z)
    k = np.clip(np.searchsorted(zl, zz, side="right") - 1, 0, len(zl) - 2)
    le_t = le[k] + (zz - zl[k]) / (zl[k + 1] - zl[k]) * (le[k + 1] - le[k])
    rh = np.minimum(100 * np.exp(le_t) / es(expected), 100)
    assert np.allclose(out["hurs"].isel(time=0).values, rh)
    assert out["hurs"].isel(time=0).values[0] == pytest.approx(80.0)        # on a level: unchanged
    assert "ta" not in out and "plev" not in out.dims
    d = {d.variable: d for d in prov.scaling}["tas"]
    assert d.parameters["extrapolated_fraction"] == pytest.approx(1 / 3)
    assert d.parameters["extrapolated_above_fraction"] == pytest.approx(1 / 3)
    assert d.parameters["extrapolated_below_fraction"] == 0.0
    assert d.parameters["extrapolation_max_m"] == pytest.approx(700.0)
    assert any("33 % of the target temperatures were extrapolated" in n for n in prov.notes)
    assert any("more than 500 m beyond the pressure levels: kept" in n for n in prov.notes)
    assert validate(out).ok


# ----------------------------------------------------------------------------- F05: extrapolation limits
def test_insufficient_levels_are_named():
    _, diag = plan(with_levels(source()), points([3000.0, 6500.0]))
    assert "above the highest level" in diag["levels_insufficient"]


def test_far_extrapolation_falls_back_coherently():
    ds = with_levels(source())
    ds.attrs["forkairos_hurs_basis"] = "liquid water (derived from the 2 m dew point with Magnus over water)"
    z = [4500.0, 6500.0]                                    # 6500 m: 700 m above the highest level
    out, prov = downscale(ds, points(z))                    # default: fallback beyond 500 m
    surf = ds.isel(time=0, lat=1, lon=1)
    t_fb = float(surf["tas"]) - 0.0065 * (6500.0 - float(surf["orog"]))
    assert float(out["tas"].isel(time=0, point=1)) == pytest.approx(t_fb)
    assert float(out["tas"].isel(time=0, point=0)) == pytest.approx(275.0 - GAMMA * 1500.0)   # inside: levels
    from forkairos.scaling import methods
    ps_t = out["ps"].isel(time=0, point=1)
    rh_q = methods.humidity_constant_q(surf["hurs"], surf["tas"], surf["ps"], out["tas"].isel(time=0, point=1), ps_t)
    assert float(out["hurs"].isel(time=0, point=1)) == pytest.approx(float(rh_q))
    p = {d.variable: d for d in prov.scaling}["tas"].parameters
    assert p["fallback_fraction"] == pytest.approx(0.5) and "fixed lapse rate" in p["fallback_method"]
    assert any("replaced there by fixed lapse rate" in n for n in prov.notes)


def test_far_extrapolation_policies():
    ds = with_levels(source())
    with pytest.raises(ValueError, match="extrapolation_policy='error'"):
        downscale(ds, points([6500.0]), ScalingOptions(extrapolation_policy="error"))
    with pytest.raises(ValueError, match="convention of the product's 2 m humidity is not verified"):
        downscale(ds, points([6500.0]))                     # fallback needs a verified hurs
    out, _ = downscale(ds, points([6300.0]), ScalingOptions(extrapolation_policy="error"))   # 500 m: allowed
    assert not out["tas"].isnull().any()
    with pytest.raises(ValueError, match="extrapolation_policy"):
        plan(ds, points([3000.0]), ScalingOptions(extrapolation_policy="ignore"))


def test_humidity_basis_is_recorded_by_the_adapters():
    from forkairos.adapters.base import complete_derived
    d = source().drop_vars("hurs")
    d["tdps"] = d["tas"] - 5.0
    assert complete_derived(d).attrs["forkairos_hurs_basis"].startswith("liquid water")
    assert "not verified" in complete_derived(source()).attrs["forkairos_hurs_basis"]


# ----------------------------------------------------------------------------- adapters
@pytest.fixture
def domain():
    return Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")


class LevelSession(FakeSession):
    def get(self, url, params, timeout):
        names = params["hourly"].split(",")
        base_names = [n for n in names if not n.endswith("hPa")]
        r = super().get(url, dict(params, hourly=",".join(base_names)), timeout)
        objs = r._payload if isinstance(r._payload, list) else [r._payload]
        for o in objs:
            n_t = len(o["hourly"]["time"])
            for n in names:
                if n.endswith("hPa"):
                    lv = int(n.split("_")[-1][:-3])
                    v = {"temperature": 5.0 - (700 - lv) / 20, "relative_humidity": 70.0,
                         "geopotential_height": LEVELS[lv]}[n.rsplit("_", 1)[0]]
                    o["hourly"][n] = [v] * n_t
        return r


def test_open_meteo_levels(domain, tmp_path):
    f = om.fetch(domain, "2026-12-22", "2026-12-22", "ecmwf_ifs025", cache_dir=tmp_path,
                 session=LevelSession(), pressure_levels=[500, 700, 600])
    ds = f.ds
    assert ds["plev"].values.tolist() == [70000.0, 60000.0, 50000.0]
    assert ds["ta"].dims == ("time", "plev", "lat", "lon")
    assert float(ds["ta"].sel(plev=70000).max()) == pytest.approx(278.15)
    assert float(ds["zg"].sel(plev=50000).max()) == pytest.approx(5800.0)
    assert validate(ds).ok
    # F09: kept as given (no ECMWF conversion applied to an unconfirmed convention), marked unverified
    assert "not verified" in ds.attrs["forkairos_hur_basis"]
    assert np.allclose(ds["hur"], 70.0)                         # the fake's value, levels below 0 C included


def test_open_meteo_archive_has_no_levels(domain, tmp_path):
    with pytest.raises(ValueError, match="no pressure levels"):
        om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path,
                 session=FakeSession(), pressure_levels=[700])


class LevelCDS(FakeCDS):
    def retrieve(self, dataset, body, target):
        if dataset != era5.DATASET_PLEV:
            return super().retrieve(dataset, body, target)
        with self.lock:                     # HDF5 is not thread-safe
            self._plev(body, target)

    def _plev(self, body, target):
        self.calls.append(body)
        n, w, s, e = body["area"]
        lat = np.arange(n, s - 1e-9, -0.25)
        lon = np.arange(w, e + 1e-9, 0.25)
        days = [pd.Timestamp(f"{body['year'][0]}-{body['month'][0]}-{d}") for d in body["day"]]
        time = pd.DatetimeIndex([d + pd.Timedelta(hours=h) for d in days for h in range(24)])
        lv = np.array([float(x) for x in body["pressure_level"]])
        per_level = {"t": 278.0 - (700 - lv) / 20, "r": np.full(lv.size, 70.0),
                     "z": np.array([LEVELS[int(x)] for x in lv]) * era5.G0}
        short = {"temperature": "t", "relative_humidity": "r", "geopotential": "z"}
        dims = ("valid_time", "pressure_level", "latitude", "longitude")
        data = {short[name]: (dims, np.broadcast_to(per_level[short[name]][None, :, None, None],
                                                    (time.size, lv.size, lat.size, lon.size)).copy())
                for name in body["variable"]}
        xr.Dataset(data, coords={"valid_time": time, "pressure_level": lv, "latitude": lat,
                                 "longitude": lon, "number": 0}).to_netcdf(target)


def test_era5_levels(domain, tmp_path):
    cds = LevelCDS()
    f = era5.fetch(domain, "2020-07-01", "2020-07-02", cache_dir=tmp_path, client=cds,
                   pressure_levels=[600, 700, 500])
    ds = f.ds
    plev_reqs = [r for r in era5.plan(domain, "2020-07-01", "2020-07-02", cache_dir=tmp_path,
                                      pressure_levels=[600, 700, 500]) if r.dataset == era5.DATASET_PLEV]
    assert len(plev_reqs) == 1 and "era5plev_700-600-500" in plev_reqs[0].target.name
    assert ds["plev"].values.tolist() == [70000.0, 60000.0, 50000.0]
    assert float(ds["zg"].sel(plev=60000).max()) == pytest.approx(4300.0)
    assert float(ds["ta"].sel(plev=70000).max()) == pytest.approx(278.0)
    assert validate(ds).ok
    assert ds.attrs["forkairos_hur_basis"].startswith("liquid water (converted from the IFS mixed phase")


@pytest.mark.network
def test_open_meteo_ifs_levels_real(domain, tmp_path):
    day = pd.Timestamp.now(tz="UTC").strftime("%Y-%m-%d")
    f = om.fetch(domain, day, day, "ecmwf_ifs025", variables=["tas", "hurs"], cache_dir=tmp_path,
                 pressure_levels=[700, 600, 500])
    zg = f.ds["zg"].mean(("time", "lat", "lon"))
    assert (np.diff(zg.values) > 0).all()                       # height rises as pressure falls


# ----------------------------------------------------------------------------- F09: unverified conventions
def test_unverified_level_humidity_is_not_used():
    ds = with_levels(source())
    ds.attrs["forkairos_hur_basis"] = "as given by Open-Meteo for gfs025 (convention not verified)"
    how = {d.variable: d for d in plan(ds, points([3000.0, 4500.0]))[0]}
    assert how["tas"].method == "pressure_levels"                      # temperature has no such issue
    assert how["hurs"].method == "interpolation" and "neither" in how["hurs"].reason
    ds.attrs["forkairos_hurs_basis"] = "liquid water (derived from the 2 m dew point with Magnus over water)"
    how = {d.variable: d for d in plan(ds, points([3000.0, 4500.0]))[0]}
    assert how["hurs"].method == "constant_specific_humidity"
    assert "not verified" in how["hurs"].reason and how["hurs"].parameters["hur_basis"].startswith("as given")


def test_provider_conventions_are_in_the_provenance(domain, tmp_path):
    f = era5.fetch(domain, "2020-07-01", "2020-07-01", cache_dir=tmp_path, client=LevelCDS(),
                   pressure_levels=[700, 600, 500])
    conv = f.provenance.config["conventions"]
    assert set(conv) >= {"hurs", "hur", "accumulations", "radiation", "heights", "native_resolution",
                         "provider_corrections"}
    assert "[C" in conv["hur"]
