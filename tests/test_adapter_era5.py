import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import Domain, validate
from forkairos.adapters import era5


@pytest.fixture
def domain():
    return Domain.from_bbox((-70.1, -33.7, -69.8, -33.4))


class FakeCDS:
    """Writes ERA5-like NetCDF files (new CDS layout) instead of downloading."""

    def __init__(self):
        self.calls = []

    def retrieve(self, dataset, body, target):
        self.calls.append(body)
        n, w, s, e = body["area"]
        lat = np.arange(n, s - 1e-9, -0.25)          # CDS: latitude descending
        lon = np.arange(w, e + 1e-9, 0.25)
        name = body["variable"][0]
        if name == "geopotential":
            z = np.full((1, lat.size, lon.size), 3500.0 * era5.G0)
            ds = xr.Dataset({"z": (("valid_time", "latitude", "longitude"), z)},
                            coords={"valid_time": [pd.Timestamp("2000-01-01")],
                                    "latitude": lat, "longitude": lon})
        else:
            days = [pd.Timestamp(f"{body['year'][0]}-{body['month'][0]}-{d}") for d in body["day"]]
            time = pd.DatetimeIndex([d + pd.Timedelta(hours=h) for d in days for h in range(24)])
            short = {v[0]: v[1] for v in era5.VARIABLES.values()}[name]
            value = {"t2m": 270.0, "d2m": 265.0, "tp": 0.0005, "ssrd": 3.6e5, "strd": 9.0e5,
                     "u10": 3.0, "v10": -4.0, "sp": 62000.0, "sf": 0.0002, "tcc": 0.5}[short]
            data = np.full((time.size, lat.size, lon.size), value)
            ds = xr.Dataset({short: (("valid_time", "latitude", "longitude"), data)},
                            coords={"valid_time": time, "latitude": lat, "longitude": lon,
                                    "number": 0, "expver": ("valid_time", ["0001"] * time.size)})
        ds.to_netcdf(target)


def test_area_snapped_outwards(domain):
    n, w, s, e = era5.snapped_area(domain)
    assert (n, w, s, e) == (-33.25, -70.25, -33.75, -69.75)


def test_plan_requests_exact_days(domain, tmp_path):
    """E6 of v0.1: 15-Jan to 10-Feb must not ask for all of January and February."""
    reqs = era5.plan(domain, "2020-01-15", "2020-02-10", ["tas"], tmp_path)
    data = [r for r in reqs if r.variable == "tas"]
    assert [r.body["month"] for r in data] == [["01"], ["02"]]
    assert data[0].body["day"][0] == "15" and len(data[0].body["day"]) == 17
    assert data[1].body["day"][-1] == "10" and len(data[1].body["day"]) == 10


def test_cache_name_depends_on_area(tmp_path):
    """E5 of v0.1: another basin with the same dates must not reuse the file."""
    a = era5.plan(Domain.from_bbox((-70.1, -33.7, -69.8, -33.4)), "2020-07-01", "2020-07-02", ["tas"], tmp_path)
    b = era5.plan(Domain.from_bbox((-72.1, -40.7, -71.8, -40.4)), "2020-07-01", "2020-07-02", ["tas"], tmp_path)
    assert a[0].target != b[0].target


def test_unknown_variable(domain, tmp_path):
    with pytest.raises(KeyError):
        era5.plan(domain, "2020-07-01", "2020-07-02", ["hurs"], tmp_path)


def test_fetch_with_fake_client(domain, tmp_path):
    client = FakeCDS()
    f = era5.fetch(domain, "2020-07-31", "2020-08-01", cache_dir=tmp_path, client=client)
    ds = f.ds
    assert ds.sizes["time"] == 48
    assert ds["lat"].values[0] < ds["lat"].values[-1]          # ascending
    assert float(ds["orog"].mean()) == pytest.approx(3500.0)
    assert float(ds["pr"].max()) == pytest.approx(0.5 / 3600)   # 0.5 mm in 1 h
    assert float(ds["rsds"].max()) == pytest.approx(100.0)      # 3.6e5 J m-2 in 1 h
    assert float(ds["rlds"].max()) == pytest.approx(250.0)
    assert float(ds["sfcWind"].max()) == pytest.approx(5.0)
    assert float(ds["sfcWindDir"].max()) == pytest.approx(323.13, abs=0.01)  # from the NW
    assert 60 < float(ds["hurs"].max()) < 80
    assert "number" not in ds.coords and "expver" not in ds.variables
    rep = validate(ds, require=("tas", "hurs", "pr", "rsds", "rlds", "sfcWind", "ps"))
    assert rep.ok, str(rep)


def test_cache_is_reused(domain, tmp_path):
    client = FakeCDS()
    era5.fetch(domain, "2020-07-01", "2020-07-01", ["tas"], cache_dir=tmp_path, client=client)
    n = len(client.calls)
    era5.fetch(domain, "2020-07-01", "2020-07-01", ["tas"], cache_dir=tmp_path, client=client)
    assert len(client.calls) == n
