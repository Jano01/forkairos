import numpy as np
import pytest
import xarray as xr

from forkairos import units


def da(x):
    return xr.DataArray(np.asarray(x, dtype=float))


def test_celsius_to_kelvin():
    assert float(units.to_canonical(da(0.0), "degC")) == pytest.approx(273.15)


def test_hpa_to_pa():
    assert float(units.to_canonical(da(650.0), "hPa")) == pytest.approx(65000.0)


def test_era5_hourly_precipitation_metres_to_flux():
    # 1 mm in one hour (ERA5: 0.001 m) -> 1 kg m-2 / 3600 s
    assert float(units.to_canonical(da(0.001), "m", interval_s=3600)) == pytest.approx(1 / 3600)


def test_era5_hourly_radiation_joules_to_watts():
    assert float(units.to_canonical(da(3.6e6), "J m-2", interval_s=3600)) == pytest.approx(1000.0)


def test_accumulation_without_interval_fails():
    with pytest.raises(ValueError, match="interval_s"):
        units.to_canonical(da(1.0), "J m-2")


def test_mm_per_hour_to_flux():
    assert float(units.to_canonical(da(3.6), "mm/hr")) == pytest.approx(0.001)


def test_unknown_units_fail():
    with pytest.raises(ValueError):
        units.to_canonical(da(1.0), "furlongs")


@pytest.mark.parametrize("u, v, expected", [(0, -5, 0), (-5, 0, 90), (0, 5, 180), (5, 0, 270)])
def test_wind_direction_is_from(u, v, expected):
    """Wind blowing towards the south (v < 0) comes from the north (0 degrees)."""
    speed, direction = units.wind_speed_direction(da(u), da(v))
    assert float(speed) == pytest.approx(5.0)
    assert float(direction) % 360 == pytest.approx(expected)


def test_humidity_round_trip():
    t = da([263.15, 273.15, 293.15])
    rh = da([30.0, 60.0, 95.0])
    td = units.dewpoint_from_relative_humidity(t, rh)
    assert np.allclose(units.relative_humidity_from_dewpoint(t, td), rh, atol=1e-6)


def test_saturation_at_dewpoint_equal_temperature():
    t = da(280.0)
    assert float(units.relative_humidity_from_dewpoint(t, t)) == pytest.approx(100.0)


def test_mixed_phase_relative_humidity_to_water():
    from forkairos.units import ifs_saturation, relative_humidity_mixed_to_water
    # above 0 C the mixed phase is water: unchanged
    assert float(relative_humidity_mixed_to_water(np.array(70.0), np.array(283.15))) == pytest.approx(70.0)
    # at -20 C saturation over ice is ~82 % of that over water (almost all ice in the IFS blend)
    rh = float(relative_humidity_mixed_to_water(np.array(100.0), np.array(253.15)))
    assert 80.0 < rh < 84.0
    assert float(ifs_saturation(np.array(240.0), "mixed")) == pytest.approx(float(ifs_saturation(np.array(240.0), "ice")))
