import numpy as np
import pandas as pd
import pytest

from forkairos import Domain, validate
from forkairos.adapters import open_meteo as om


class FakeResponse:
    def __init__(self, status, payload):
        self.status_code, self._payload, self.text = status, payload, str(payload)[:100]

    def json(self):
        return self._payload


class FakeSession:
    """Answers like the Open-Meteo API with elevation=nan: one object per location."""

    def __init__(self, shift=0.0, empty=(), fail_first=0):
        self.calls, self.params = 0, []
        self.shift, self.empty, self.fail_first = shift, set(empty), fail_first

    def get(self, url, params, timeout):
        self.calls += 1
        self.params.append(dict(params, url=url))
        if self.calls <= self.fail_first:
            return FakeResponse(429, {"reason": "Too many requests"})
        lats = [float(x) for x in params["latitude"].split(",")]
        lons = [float(x) for x in params["longitude"].split(",")]
        days = pd.date_range(params["start_date"], params["end_date"], freq="D")
        t = pd.date_range(days[0], days[-1] + pd.Timedelta(hours=23), freq="1h")
        unix = (t.astype("int64") // 10**9).tolist()
        values = {"temperature_2m": -10.0, "dew_point_2m": -15.0, "relative_humidity_2m": 60.0,
                  "precipitation": 0.36, "shortwave_radiation": 200.0, "wind_speed_10m": 5.0,
                  "wind_direction_10m": 270.0, "surface_pressure": 650.0, "cloud_cover": 40.0}
        out = []
        for a, b in zip(lats, lons):
            hourly = {"time": unix}
            for name in params["hourly"].split(","):
                hourly[name] = [None if name in self.empty else values[name]] * len(unix)
            out.append({"latitude": a + self.shift, "longitude": b, "elevation": 3000.0 + 1000 * (a + 34),
                        "hourly": hourly})
        return FakeResponse(200, out if len(out) > 1 else out[0])


@pytest.fixture
def domain():
    return Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")   # SPTC D-011


def test_grid_nodes_are_multiples_of_spacing(domain):
    lat, lon = om.grid_nodes(domain, 0.25)
    assert lat.tolist() == [-33.75, -33.5] and lon.tolist() == [-70.0, -69.75]
    assert np.allclose(np.round(lat / 0.25), lat / 0.25)


def test_request_disables_downscaling_and_pins_model(domain, tmp_path):
    s = FakeSession()
    om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=s)
    p = s.params[0]
    assert p["url"] == om.ARCHIVE and p["models"] == "era5"
    assert p["elevation"] == ",".join(["nan"] * 4)                 # E2 of v0.1
    assert p["cell_selection"] == "nearest" and p["wind_speed_unit"] == "ms"


def test_forecast_models_use_forecast_endpoint(domain, tmp_path):
    s = FakeSession()
    om.fetch(domain, "2026-12-22", "2026-12-23", "ecmwf_ifs025", cache_dir=tmp_path, session=s)
    assert s.params[0]["url"] == om.FORECAST                       # E7: endpoint by model, not dates


def test_units_and_orog(domain, tmp_path):
    f = om.fetch(domain, "2020-07-01", "2020-07-02", "era5", variables=om.DEFAULT + ["clt"],
                 cache_dir=tmp_path, session=FakeSession())
    ds = f.ds
    assert dict(ds.sizes) == {"time": 48, "lat": 2, "lon": 2}
    assert float(ds["tas"].max()) == pytest.approx(263.15)
    assert float(ds["pr"].max()) == pytest.approx(0.36 / 3600)
    assert float(ds["ps"].max()) == pytest.approx(65000.0)
    assert float(ds["clt"].max()) == pytest.approx(0.40)
    assert float(ds["sfcWindDir"].max()) == pytest.approx(270.0)
    assert float(ds["uas"].max()) == pytest.approx(5.0)            # wind from the west blows east
    assert ds["orog"].sel(lat=-33.5).values.tolist() == [3500.0, 3500.0]
    rep = validate(ds, require=("tas", "hurs", "pr", "rsds", "sfcWind", "ps"))
    assert rep.ok, str(rep)
    assert any("CC BY 4.0" in n for n in f.provenance.notes)


def test_returned_cell_must_be_the_requested_node(domain, tmp_path):
    with pytest.raises(RuntimeError, match="not the assumed regular"):
        om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=FakeSession(shift=0.2))


def test_model_without_a_variable_fails_clearly(domain, tmp_path):
    """Found on 22-dec-2026: era5_land via Open-Meteo gives only temperature and humidity."""
    with pytest.raises(KeyError, match="returned no data"):
        om.fetch(domain, "2020-07-01", "2020-07-01", "era5_land", cache_dir=tmp_path,
                 session=FakeSession(empty={"precipitation"}))


def test_no_longwave(domain, tmp_path):
    with pytest.raises(KeyError, match="longwave"):
        om.fetch(domain, "2020-07-01", "2020-07-01", variables=["tas", "rlds"], cache_dir=tmp_path,
                 session=FakeSession())


def test_irregular_models_not_offered(domain):
    with pytest.raises(KeyError):
        om.fetch(domain, "2020-07-01", "2020-07-01", model="gfs_seamless")


def test_cache_avoids_second_call(domain, tmp_path):
    s = FakeSession()
    om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=s)
    om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=s)
    assert s.calls == 1


def test_retries_on_rate_limit(domain, tmp_path, monkeypatch):
    monkeypatch.setattr(om.time, "sleep", lambda s: None)
    s = FakeSession(fail_first=2)
    f = om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=s)
    assert s.calls == 3 and f.ds.sizes["time"] == 24


def test_batches_split_points(domain, tmp_path):
    s = FakeSession()
    om.fetch(domain, "2020-07-01", "2020-07-01", "era5_land", variables=["tas", "hurs"], cache_dir=tmp_path,
             session=s, batch=4)
    assert s.calls == 3              # 3 x 3 = 9 nodes of 0.1 deg in batches of 4


@pytest.mark.network
def test_real_era5_headwaters(domain, tmp_path):
    try:
        f = om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path)
    except Exception as exc:                      # offline or API down: not a failure of forkairos
        pytest.skip(f"Open-Meteo not reachable: {exc}")
    assert f.ds.sizes["time"] == 24
    assert 2500 < float(f.ds["orog"].min()) < float(f.ds["orog"].max()) < 5000
    assert validate(f.ds).ok


def test_humidity_basis_only_where_checked(domain, tmp_path):
    f = om.fetch(domain, "2020-07-01", "2020-07-01", "era5", cache_dir=tmp_path, session=FakeSession())
    assert f.ds.attrs["forkairos_hurs_basis"].startswith("liquid water")
    assert any("surface_pressure, not the model's own" in n for n in f.provenance.notes)
    g = om.fetch(domain, "2026-12-22", "2026-12-22", "ecmwf_ifs025", cache_dir=tmp_path / "g", session=FakeSession())
    assert "not verified" in g.ds.attrs["forkairos_hurs_basis"]
