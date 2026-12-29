import numpy as np
import pytest

from forkairos import vocabulary
from forkairos.schema import validate


def test_valid_dataset_passes(intermediate):
    rep = validate(intermediate, require=vocabulary.SNOW_MODEL_CORE)
    assert rep.ok, str(rep)
    assert rep.time_step.total_seconds() == 3600


def test_top_of_atmosphere_radiation_as_longwave_fails(intermediate):
    """Regression for E1 (v0.1): Open-Meteo 'terrestrial_radiation' is TOA solar,
    zero at night. Used as longwave it must be rejected."""
    ds = intermediate.copy()
    ds["rlds"] = ds["rsds"] * 2.0  # 0 at night, ~1400 at noon
    ds["rlds"].attrs = vocabulary.VARIABLES["rlds"].attrs()
    rep = validate(ds)
    assert not rep.ok
    assert any(i.variable == "rlds" for i in rep.errors)


def test_missing_orog_is_error(intermediate):
    rep = validate(intermediate.drop_vars("orog"))
    assert any(i.variable == "orog" for i in rep.errors)


def test_time_varying_orog_is_error(intermediate):
    ds = intermediate.copy()
    ds["orog"] = ds["orog"].expand_dims(time=ds.time)
    assert any(i.variable == "orog" for i in validate(ds).errors)


def test_wrong_units_is_error(intermediate):
    ds = intermediate.copy()
    ds["tas"].attrs["units"] = "degC"
    assert any(i.variable == "tas" and "Units" in i.message for i in validate(ds).errors)


def test_nan_is_error(intermediate):
    ds = intermediate.copy(deep=True)
    ds["pr"][0, 0, 0] = np.nan
    assert any(i.variable == "pr" and "NaN" in i.message for i in validate(ds).errors)


def test_negative_precipitation_is_error(intermediate):
    ds = intermediate.copy(deep=True)
    ds["pr"][0, 0, 0] = -1e-5
    assert any(i.variable == "pr" for i in validate(ds).errors)


def test_irregular_time_is_error(intermediate):
    ds = intermediate.isel(time=[0, 1, 2, 4, 5])
    assert any("Irregular" in i.message for i in validate(ds).errors)


def test_missing_required_variable(intermediate):
    rep = validate(intermediate.drop_vars("rlds"), require=vocabulary.SNOW_MODEL_CORE)
    assert any(i.variable == "rlds" for i in rep.errors)


def test_unknown_variable_is_only_warning(intermediate):
    ds = intermediate.copy()
    ds["foo"] = ds["tas"] * 0
    rep = validate(ds)
    assert rep.ok and any(i.variable == "foo" for i in rep.warnings)


def test_legacy_names_are_aliases():
    assert vocabulary.canonical_name("temperature_2m") == "tas"
    assert vocabulary.canonical_name("longwave_radiation") == "rlds"
    with pytest.raises(KeyError):
        vocabulary.get("not_a_variable")


def test_infinite_values_are_errors(intermediate):
    ds = intermediate.copy(deep=True)
    ds["tas"][0, 0, 0] = np.inf
    rep = validate(ds)
    assert any("infinite" in str(e) for e in rep.errors)


def test_snowfall_above_precipitation_is_error(intermediate):
    ds = intermediate.copy(deep=True)
    ds["prsn"] = ds["pr"] * 2
    ds["prsn"].attrs = {**ds["pr"].attrs, "standard_name": "snowfall_flux"}
    rep = validate(ds)
    assert any("Snowfall above" in str(e) for e in rep.errors)


def test_speed_inconsistent_with_components_is_warning(intermediate):
    ds = intermediate.copy(deep=True)
    if not {"uas", "vas", "sfcWind"} <= set(ds.data_vars):
        pytest.skip("fixture without wind components")
    ds["sfcWind"] = ds["sfcWind"] * 0 + 50.0
    rep = validate(ds)
    assert any("magnitude of (uas, vas)" in str(w) for w in rep.warnings)
