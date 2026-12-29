"""CR2MET adapter, offline: the CR2 server is replaced by one that serves monthly files
built here as the real ones are (int16 with scale_factor/add_offset and missing_value, daily
labels counted from the last day of the previous month, ``original_file`` in v2.5_best)."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forkairos import Domain, provenance
from forkairos.adapters import cr2met as C

LAT = np.round(np.arange(-34.475, -32.999, 0.05), 3)       # centres x.x25 / x.x75
LON = np.round(np.arange(-70.975, -69.499, 0.05), 3)
DOM = Domain.from_bbox((-70.2, -33.7, -69.9, -33.5), name="yeso")


def monthly(version, var, month, days=None, original=None, step=0.05):
    m = pd.Timestamp(month)
    n = days or m.days_in_month
    t = np.arange(1, n + 1)
    lat = LAT if step == 0.05 else np.round(np.arange(-34.45, -33.0, step), 3)
    shape = (n, lat.size, LON.size)
    base = (t[:, None, None] + 0 * lat[None, :, None] + 0 * LON[None, None, :]).astype(float)
    if var == "txn":
        data = {"tmin": base - 5.0, "tmax": base + 10.0}
        units = "Celsius"
    else:
        data = {var: base * 0.5 + (lat[None, :, None] + 35)}
        units = "mm/day" if var == "pr" else "mm"
    ds = xr.Dataset({k: (("time", "lat", "lon"), v, {"units": units}) for k, v in data.items()},
                    coords={"time": ("time", t, {"units": f"days since {(m - pd.Timedelta('1D')):%Y-%m-%d}",
                                                  "calendar": "standard"}), "lat": lat, "lon": LON})
    ds.attrs = {"authors": "Boisier et al.", "creation_date": "01-Jan-2026"}
    if original:
        ds.attrs["original_file"] = original
    enc = {k: {"dtype": "int16", "scale_factor": 0.01, "add_offset": 300.0, "_FillValue": -32768} for k in data}
    return ds, enc


class Server:
    """GET: listings of /browse and monthly files of /download, built on demand."""

    def __init__(self, tmp, months=None, original=None, days=None, step=0.05):
        self.tmp, self.months, self.original, self.days, self.step = tmp, months or {}, original or {}, days, step
        self.calls = []

    def get(self, url, timeout=None):
        self.calls.append(url)
        r = _Resp()
        if "/browse/" in url:
            ver, var = url.split("/browse/cr2met/")[1].split("/")[:2]
            tag = C.FOLDERS[var][1]
            r.text = "".join(f'<a href="CR2MET_{tag}_{ver}_day_{m[:4]}_{m[5:]}_005deg.nc">x</a>'
                             for m in self.months.get((ver, var), []))
            return r
        name = url.rsplit("/", 1)[1]
        parts = name.split("_")
        ver = url.split("/download/cr2met/")[1].split("/")[0]
        var = url.split("/download/cr2met/")[1].split("/")[1]
        month = f"{parts[-3]}-{parts[-2]}"
        if month not in self.months.get((ver, var), []):
            r.status_code = 404
            return r
        ds, enc = monthly(ver, var, month, self.days, self.original.get(month), self.step)
        p = self.tmp / f"srv_{ver}_{var}_{month}.nc"
        ds.to_netcdf(p, encoding=enc)
        r.content = p.read_bytes()
        return r


class _Resp:
    status_code = 200
    content = b""
    text = ""

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(self.status_code)


def test_listing_and_plan(tmp_path):
    srv = Server(tmp_path, {("v2.5_R1", "pr"): ["2021-12", "2022-01"]})
    assert C.availability("v2.5_R1", "pr", session=srv) == ["2021-12", "2022-01"]
    with pytest.raises(KeyError):
        C.availability("v2.5_NRT", "sf")
    with pytest.raises(KeyError, match="sf"):
        C.plan("2021-01-01", "2021-01-31", "v2.5_R1", ["sf"])
    with pytest.raises(ValueError, match="version"):
        C.plan("2021-01-01", "2021-01-31", "v3")
    with pytest.raises(ValueError, match="starts"):
        C.plan("2022-01-01", "2022-02-01", "v2.5_NRT")
    reqs = C.plan("2021-12-15", "2022-01-10", "v2.5", ["pr", "txn"], DOM, tmp_path)
    assert len(reqs) == 4 and reqs[0].url.endswith("v2.5/pr/v2.5_day/CR2MET_pr_v2.5_day_2021_12_005deg.nc")
    assert reqs[2].url.endswith("CR2MET_tmin_tmax_v2.5_day_2021_12_005deg.nc")
    assert C.url("v2.5_best", "et0", pd.Timestamp("2026-12-01")).endswith("CR2MET_et0hsm_v2.5_best_day_2026_12_005deg.nc")


def test_best_composition_values_cache_and_file(tmp_path):
    months = {("v2.5_best", "pr"): ["2021-12", "2022-01"], ("v2.5_best", "txn"): ["2021-12", "2022-01"]}
    orig = {"2021-12": "/x/v2.5_day/CR2MET_pr_v2.5_day_2021_12_005deg.nc",
            "2022-01": "/x/v2.5_R1_day/CR2MET_pr_v2.5_R1_day_2022_01_005deg.nc"}
    srv = Server(tmp_path, months, orig)
    ds, prov = C.fetch(DOM, "2021-12-20", "2022-01-05", "v2.5_best", ["pr", "txn"], tmp_path / "cache", srv)
    assert ds.sizes["time"] == 17 and str(ds.time.values[0])[:10] == "2021-12-20"
    assert sorted(ds.data_vars) == ["pr", "tmax", "tmin"]
    assert prov.config["composition_by_month"] == {"2021-12": {"pr": "v2.5", "txn": "v2.5"},
                                                   "2022-01": {"pr": "v2.5_R1", "txn": "v2.5_R1"}}
    assert ds.attrs["versions_effective"] == "v2.5,v2.5_R1"
    # the domain box plus one cell; values decoded from int16 (day of month for tmin + 5)
    assert ds.lat.min() <= -33.7 and ds.lat.max() >= -33.5 and ds.sizes["lon"] < LON.size
    assert np.allclose(ds.tmin.sel(time="2022-01-03"), 3 - 5.0, atol=0.006)
    lat = ds.lat.values
    assert np.allclose(ds.pr.sel(time="2021-12-31").isel(lon=0), 31 * 0.5 + lat + 35, atol=0.006)
    assert ds.pr.attrs["units"] == "mm/day" and ds.tmax.attrs["units"] == "Celsius"
    assert "[T]" in ds.attrs["day_convention"]
    n = len(srv.calls)
    again, _ = C.fetch(DOM, "2021-12-20", "2022-01-05", "v2.5_best", ["pr", "txn"], tmp_path / "cache", srv)
    assert len(srv.calls) == n and again.identical(ds)                 # from the cache
    p = C.write(ds, tmp_path / "ref.nc", prov)
    assert provenance.check(p, full=True) == []
    back = xr.open_dataset(p)
    assert back.pr.attrs["cell_methods"] == "time: mean" and back.tmin.attrs["standard_name"] == "air_temperature"
    assert any("No factor" in n for n in prov.notes)


def test_missing_days_and_files_are_errors(tmp_path):
    srv = Server(tmp_path, {("v2.5", "pr"): ["2021-11"]}, days=29)
    with pytest.raises(ValueError, match="1 days missing"):
        C.fetch(DOM, "2021-11-01", "2021-11-30", "v2.5", ["pr"], tmp_path / "c1", srv)
    srv = Server(tmp_path, {("v2.5", "pr"): ["2021-11"]})
    with pytest.raises(FileNotFoundError):
        C.fetch(DOM, "2021-11-20", "2021-12-02", "v2.5", ["pr"], tmp_path / "c2", srv)
    far = Domain.from_bbox((-60.0, -20.0, -59.0, -19.0), name="far")
    with pytest.raises(ValueError, match="outside"):
        C.fetch(far, "2021-11-01", "2021-11-30", "v2.5", ["pr"], tmp_path / "c3", srv)
    srv = Server(tmp_path, {("v2.5", "pr"): ["2021-11"]}, step=0.1)
    with pytest.raises(ValueError, match="0.05"):
        C.fetch(DOM, "2021-11-01", "2021-11-30", "v2.5", ["pr"], tmp_path / "c4", srv)
