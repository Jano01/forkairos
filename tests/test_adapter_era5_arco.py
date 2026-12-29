"""ARCO-ERA5 adapter, with a fake store (no network)."""
import json

import numpy as np
import pandas as pd
import pytest

numcodecs = pytest.importorskip("numcodecs")

from forkairos import Domain  # noqa: E402
from forkairos.adapters import era5_arco  # noqa: E402
from forkairos.adapters.era5_arco import NLAT, NLON, hour_index  # noqa: E402

DOMAIN = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")   # El Yeso area
BASE = {"2m_temperature": 260.0, "2m_dewpoint_temperature": 255.0, "total_precipitation": 0.0036,
        "surface_solar_radiation_downwards": 3.6e5, "surface_thermal_radiation_downwards": 7.2e5,
        "10m_u_component_of_wind": 1.0, "10m_v_component_of_wind": -2.0, "surface_pressure": 65000.0,
        "geopotential_at_surface": 3500 * 9.80665, "temperature": 250.0, "geopotential": 50000.0,
        "specific_humidity": 0.001, "snowfall": 0.0, "total_cloud_cover": 0.5}


def field(array, hour, nlev=None):
    """Synthetic global field: value + row and column signature + hour."""
    rows = np.arange(NLAT, dtype="f8")[:, None]
    cols = np.arange(NLON, dtype="f8")[None, :]
    g = BASE[array] * (1 + 1e-4 * rows + 1e-6 * cols) + 0 * hour
    if nlev is not None:
        # level k is the k-th lowest pressure: geopotential must fall as k (pressure) grows
        g = np.stack([g * ((1 - 0.1 * k) if array == "geopotential" else (1 + 0.01 * k)) for k in range(nlev)])
    return g.astype("<f4")


class FakeStore:
    def __init__(self, stop="2026-09-30", stop_t="2026-12-17", arrays=None):
        self.calls = 0
        names = arrays or list(BASE)
        meta = {".zattrs": {"valid_time_stop": stop, "valid_time_stop_era5t": stop_t, "last_updated": "x"}}
        meta.update({f"{a}/.zarray": {} for a in names})
        self.meta = json.dumps({"metadata": meta}).encode()

    def __call__(self, path):
        self.calls += 1
        if path == ".zmetadata":
            return self.meta
        array, key = path.split("/")
        idx = [int(k) for k in key.split(".")]
        nlev = len(era5_arco.LEVELS) if len(idx) == 4 else None
        return numcodecs.Blosc().encode(field(array, idx[0], nlev))


def test_box_index_chile_and_across_zero():
    rows, cols, lat, lon = era5_arco.box_index([-33.5, -70.0, -33.75, -69.75])
    assert list(lat) == [-33.5, -33.75] and list(lon) == [-70.0, -69.75]
    assert list(rows) == [494, 495] and list(cols) == [1160, 1161]
    _, cols, _, lon = era5_arco.box_index([1.0, -0.5, 0.0, 0.5])
    assert list(cols) == [1438, 1439, 0, 1, 2] and list(lon) == [-0.5, -0.25, 0.0, 0.25, 0.5]


def test_hour_index_is_hours_since_1900():
    assert hour_index(pd.Timestamp("1900-01-01")) == 0
    assert hour_index(pd.Timestamp("1900-01-02 03:00")) == 27


def test_plan_one_file_per_day_and_orog(tmp_path):
    reqs = era5_arco.plan(DOMAIN, "2020-07-30", "2020-08-01", cache_dir=tmp_path, pressure_levels=[600, 700])
    kinds = [r.dataset for r in reqs]
    # three days plus the stamp 2-Aug 00:00 that closes the last interval
    assert kinds.count("arco-single") == 4 and kinds.count("arco-plev") == 4 and kinds[-1] == "arco-orog"
    assert reqs[-3].body["day"] == "2020-08-02" and reqs[-3].body["hours"] == 1
    assert reqs[1].body["levels"] == [700, 600]
    with pytest.raises(ValueError, match="not in ARCO"):
        era5_arco.plan(DOMAIN, "2020-07-01", "2020-07-01", cache_dir=tmp_path, pressure_levels=[650, 666])
    with pytest.raises(KeyError):
        era5_arco.plan(DOMAIN, "2020-07-01", "2020-07-01", ["nope"], cache_dir=tmp_path)


def test_fetch_values_units_and_cache(tmp_path):
    store = FakeStore()
    f = era5_arco.fetch(DOMAIN, "2020-07-01", "2020-07-02", cache_dir=tmp_path, getter=store, workers=4)
    ds = f.ds
    assert ds.sizes["time"] == 48 and ds.sizes["lat"] == 2 and ds.sizes["lon"] == 2
    # the cell at row 494, column 1160 of the fake global field
    sig = 1 + 1e-4 * 494 + 1e-6 * 1160
    cell = dict(lat=-33.5, lon=-70.0)
    assert float(ds["tas"].sel(**cell)[0]) == pytest.approx(260.0 * sig, rel=1e-6)
    assert float(ds["pr"].sel(**cell)[0]) == pytest.approx(0.0036 * sig / 3.6, rel=1e-5)   # m/h -> kg m-2 s-1
    assert float(ds["rsds"].sel(**cell)[0]) == pytest.approx(100.0 * sig, rel=1e-5)       # J m-2 per hour -> W m-2
    assert float(ds["orog"].sel(**cell)) == pytest.approx(3500.0 * sig, rel=1e-5)
    assert f.provenance.config["adapter"] == "era5_arco"
    assert not any("ERA5T" in n for n in f.provenance.notes)
    # everything cached: no store access the second time
    def no_network(path):
        raise AssertionError(f"downloaded {path} again")
    era5_arco.fetch(DOMAIN, "2020-07-01", "2020-07-02", cache_dir=tmp_path, getter=no_network)


def test_era5t_is_noted_and_beyond_the_store_is_refused(tmp_path):
    store = FakeStore(stop="2020-07-01", stop_t="2020-07-03")
    f = era5_arco.fetch(DOMAIN, "2020-07-01", "2020-07-02", ["tas"], cache_dir=tmp_path, getter=store)
    assert any("ERA5T" in n and "2020-07-02..2020-07-03" in n for n in f.provenance.notes)
    with pytest.raises(ValueError, match="reaches 2020-07-03"):
        era5_arco.fetch(DOMAIN, "2020-07-03", "2020-07-04", ["tas"], cache_dir=tmp_path, getter=store)


def test_missing_array_in_store(tmp_path):
    store = FakeStore(arrays=["2m_temperature", "geopotential_at_surface"])
    with pytest.raises(KeyError, match="2m_dewpoint_temperature"):
        era5_arco.fetch(DOMAIN, "2020-07-01", "2020-07-01", ["tas", "tdps"], cache_dir=tmp_path, getter=store)


def test_relative_humidity_ifs_water_and_ice():
    p = 60000.0
    for t, es in [(283.15, 611.21 * np.exp(17.502 * (283.15 - 273.16) / (283.15 - 32.19))),     # water
                  (240.15, 611.21 * np.exp(22.587 * (240.15 - 273.16) / (240.15 + 0.7)))]:     # ice
        e = 0.5 * es
        q = 0.621981 * e / (p - (1 - 0.621981) * e)
        assert era5_arco.relative_humidity_ifs(np.array(t), np.array(q), np.array(p)) == pytest.approx(50.0, rel=1e-9)


def test_pressure_levels(tmp_path, monkeypatch):
    monkeypatch.setattr(era5_arco, "LEVELS", (500, 600, 700, 850))   # small fake column
    store = FakeStore()
    f = era5_arco.fetch(DOMAIN, "2020-07-01", "2020-07-01", ["tas"], cache_dir=tmp_path,
                        pressure_levels=[700, 500], getter=store, workers=4)
    ds = f.ds
    assert list(ds["plev"].values) == [70000.0, 50000.0]
    sig = 1 + 1e-4 * 494 + 1e-6 * 1160
    cell = dict(lat=-33.5, lon=-70.0, time=ds.time[0])
    # level 700 is index 2 of the fake column, 500 index 0
    assert float(ds["ta"].sel(plev=70000.0, **cell)) == pytest.approx(250.0 * sig * 1.02, rel=1e-6)
    assert float(ds["zg"].sel(plev=50000.0, **cell)) == pytest.approx(50000.0 * sig / 9.80665, rel=1e-6)
    t, q = 250.0 * sig * 1.02, 0.001 * sig * 1.02
    from forkairos.units import relative_humidity_mixed_to_water
    mixed = float(era5_arco.relative_humidity_ifs(np.array(t), np.array(q), np.array(70000.0)))
    assert float(ds["hur"].sel(plev=70000.0, **cell)) == pytest.approx(           # over water
        float(relative_humidity_mixed_to_water(mixed, t)), rel=1e-5)
    assert float(ds["hur"].sel(plev=70000.0, **cell)) < mixed                   # below 0 C: lower
    assert any("hur derived" in n for n in f.provenance.notes)


def test_traffic_estimate(tmp_path):
    reqs = era5_arco.plan(DOMAIN, "2020-07-01", "2020-07-31", cache_dir=tmp_path, pressure_levels=[700])
    gb = era5_arco.traffic_gb(reqs)
    hours = 31 * 24 + 1                                    # plus the closing stamp 1-Aug 00:00
    assert gb == pytest.approx((hours * 8 * 2.5 + hours * 3 * 85 + 2.5) / 1024)


def test_underground_humidity_follows_the_ecmwf_convention():
    import xarray as xr
    t = xr.DataArray([[270.0]], dims=("lat", "lon"))
    ds = xr.Dataset({
        "hur": (("plev", "lat", "lon"), [[[30.0]], [[60.0]]]),
        "zg": (("plev", "lat", "lon"), [[[3000.0]], [[4200.0]]]),
        "orog": t * 0 + 3500.0, "tas": t, "tdps": t - 2.0}, coords={"plev": [70000.0, 60000.0]})
    out, frac = era5_arco.underground_humidity(ds)
    assert frac == 0.5
    near = float(100.0 * era5_arco._es_water(268.0) / era5_arco._es_water(270.0))   # over water
    assert float(out["hur"].sel(plev=70000.0)) == pytest.approx(near)      # below ground: 2 m value
    assert float(out["hur"].sel(plev=60000.0)) == 60.0                     # above ground: unchanged
    assert out["hur"].dims == ("plev", "lat", "lon")
    # dewpoint = temperature above 0 C -> saturated
    assert float(era5_arco.relative_humidity_ifs_dewpoint(280.0, 280.0)) == pytest.approx(100.0)


@pytest.mark.network
def test_real_day(tmp_path):
    """One real day of precipitation from the public store (about 26 global hourly chunks of
    ~2.5 MB: ~65 MB with the altitude); verification/providers_arco.py also compares with a cache."""
    f = era5_arco.fetch(DOMAIN, "2020-07-03", "2020-07-03", variables=["pr"], cache_dir=tmp_path)
    ds = f.ds
    assert ds.sizes["time"] == 24 and str(ds.time.values[0])[:16] == "2020-07-03T01:00"
    assert ds.attrs["time_coverage_end"].startswith("2020-07-04T00:00")
    assert float(ds.pr.min()) >= 0 and 1500 < float(ds.orog.mean()) < 4500
