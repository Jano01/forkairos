from pathlib import Path
import tempfile
import threading
import time
import zipfile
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
    """Writes ERA5-like NetCDF files (new CDS layout) instead of downloading. Like the
    real CDS, a request mixing instantaneous and accumulated variables comes back as a
    zip with one NetCDF per step type."""

    lock = threading.Lock()      # HDF5 is not thread-safe: the fake writes one file at a time

    def __init__(self):
        self.calls = []

    def retrieve(self, dataset, body, target):
        with self.lock:
            self._retrieve(dataset, body, target)

    def _retrieve(self, dataset, body, target):
        self.calls.append(body)
        n, w, s, e = body["area"]
        lat = np.arange(n, s - 1e-9, -0.25)          # CDS: latitude descending
        lon = np.arange(w, e + 1e-9, 0.25)
        if body["variable"] == ["geopotential"]:
            z = np.full((1, lat.size, lon.size), 3500.0 * era5.G0)
            ds = xr.Dataset({"z": (("valid_time", "latitude", "longitude"), z)},
                            coords={"valid_time": [pd.Timestamp("2000-01-01")],
                                    "latitude": lat, "longitude": lon})
            ds.to_netcdf(target)
            return
        days = [pd.Timestamp(f"{body['year'][0]}-{body['month'][0]}-{d}") for d in body["day"]]
        time = pd.DatetimeIndex([d + pd.Timedelta(hours=h) for d in days for h in range(24)])
        info = {v[0]: (v[1], v[3]) for v in era5.VARIABLES.values()}
        value = {"t2m": 270.0, "d2m": 265.0, "tp": 0.0005, "ssrd": 3.6e5, "strd": 9.0e5,
                 "u10": 3.0, "v10": -4.0, "sp": 62000.0, "sf": 0.0002, "tcc": 0.5}
        coords = {"valid_time": time, "latitude": lat, "longitude": lon,
                  "number": 0, "expver": ("valid_time", ["0001"] * time.size)}
        groups = {}
        for name in body["variable"]:
            short, accumulated = info[name]
            data = np.full((time.size, lat.size, lon.size), value[short])
            groups.setdefault("accum" if accumulated else "instant", {})[short] = (
                ("valid_time", "latitude", "longitude"), data)
        if len(groups) == 1:
            xr.Dataset(next(iter(groups.values())), coords=coords).to_netcdf(target)
            return
        with tempfile.TemporaryDirectory() as d, zipfile.ZipFile(target, "w") as z:
            for step, data_vars in groups.items():
                part = Path(d) / f"data_stream-oper_stepType-{step}.nc"
                xr.Dataset(data_vars, coords=coords).to_netcdf(part)
                z.write(part, part.name)


def test_area_snapped_outwards(domain):
    n, w, s, e = era5.snapped_area(domain)
    assert (n, w, s, e) == (-33.25, -70.25, -33.75, -69.75)


def test_plan_requests_exact_days(domain, tmp_path):
    """E6 of v0.1: 15-Jan to 10-Feb must not ask for all of January and February."""
    reqs = era5.plan(domain, "2020-01-15", "2020-02-10", ["tas"], tmp_path)
    data = [r for r in reqs if r.variables == ["tas"]]
    assert [r.body["month"] for r in data] == [["01"], ["02"]]
    assert data[0].body["day"][0] == "15" and len(data[0].body["day"]) == 17
    # the last interval of 10-Feb ends at 11-Feb 00:00, stamped there: 11-Feb is asked for too
    assert data[1].body["day"][-1] == "11" and len(data[1].body["day"]) == 11


def test_plan_bundles_variables_per_month(domain, tmp_path):
    """The CDS queues each request for hours: one request a month, all variables in it."""
    reqs = era5.plan(domain, "2020-07-01", "2020-08-31", cache_dir=tmp_path, pressure_levels=[700, 500])
    single = [r for r in reqs if r.dataset == era5.DATASET and r.variables != ["orog"]]
    plev = [r for r in reqs if r.dataset == era5.DATASET_PLEV]
    # plus the closing stamp 1-Sep 00:00, asked alone (the period ends on a month's last day)
    assert len(single) == 3 and len(plev) == 3 and len(reqs) == 7
    assert single[-1].body["day"] == ["01"] and single[-1].body["time"] == ["00:00"]
    assert single[-1].body["month"] == ["09"] and single[-1].target.name.split("_")[2] == "00h"
    assert single[0].variables == era5.DEFAULT
    assert single[0].body["variable"] == [era5.VARIABLES[v][0] for v in era5.DEFAULT]
    assert plev[0].body["variable"] == ["temperature", "relative_humidity", "geopotential"]
    other = era5.plan(domain, "2020-07-01", "2020-07-31", ["tas"], tmp_path)
    assert other[0].target != single[0].target             # another variable set, another file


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


class SlowCDS:
    """Waits like the CDS queue, then writes bytes. Counts how many requests of each
    dataset are open at once; can fail on one variable or reject for a full queue."""

    def __init__(self, wait=0.2, fail=None, reject=0):
        self.wait, self.fail, self.reject = wait, fail, reject
        self.active, self.peak, self.peak_all = {}, {}, 0
        self.lock = threading.Lock()

    def retrieve(self, dataset, body, target):
        with self.lock:
            if self.reject > 0:
                self.reject -= 1
                raise RuntimeError("The job has been rejected. Maximum number queued requests "
                                   "for this dataset has been reached.")
            self.active[dataset] = self.active.get(dataset, 0) + 1
            self.peak[dataset] = max(self.peak.get(dataset, 0), self.active[dataset])
            self.peak_all = max(self.peak_all, sum(self.active.values()))
        time.sleep(self.wait)
        with self.lock:
            self.active[dataset] -= 1
        if self.fail in body["variable"]:
            raise RuntimeError("request failed")
        Path(target).write_bytes(b"fake")


def test_download_one_queued_per_dataset(domain, tmp_path):
    """Never two open requests of the same dataset; the two datasets in parallel."""
    reqs = era5.plan(domain, "2020-07-01", "2020-08-02", cache_dir=tmp_path, pressure_levels=[700])
    cds = SlowCDS()
    era5.download(reqs, client=cds)
    assert cds.peak == {era5.DATASET: 1, era5.DATASET_PLEV: 1} and cds.peak_all == 2
    assert all(r.target.exists() for r in reqs)


def test_download_retries_when_the_queue_is_full(domain, tmp_path):
    reqs = era5.plan(domain, "2020-07-01", "2020-07-02", cache_dir=tmp_path)
    cds = SlowCDS(wait=0.0, reject=2)
    era5.download(reqs, client=cds, retry_wait=0.01)
    assert cds.reject == 0 and all(r.target.exists() for r in reqs)


def test_download_gives_up_after_max_wait(domain, tmp_path):
    reqs = era5.plan(domain, "2020-07-01", "2020-07-02", cache_dir=tmp_path)
    with pytest.raises(RuntimeError, match="Maximum number queued"):
        era5.download(reqs, client=SlowCDS(wait=0.0, reject=100), retry_wait=0.01, max_wait=0.03)


def test_download_failure_keeps_the_rest(domain, tmp_path):
    reqs = era5.plan(domain, "2020-07-01", "2020-08-02", ["tas"], cache_dir=tmp_path)
    reqs[0].body["variable"] = ["boom"]                    # July fails, August and orog do not
    with pytest.raises(RuntimeError, match="1 of 3"):
        era5.download(reqs, client=SlowCDS(wait=0.0, fail="boom"))
    assert [r.target.exists() for r in reqs] == [False, True, True]
