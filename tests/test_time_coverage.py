"""F02: the data must cover the whole physical period asked for (end-of-interval labels)."""
import pandas as pd
import pytest

from forkairos import validate
from forkairos.adapters import base, local

from test_adapter_local import chm14_file


def test_whole_days_hourly_and_3_hourly():
    h = base.expected_times("2020-07-01", "2020-07-02", "1h")
    assert len(h) == 48 and h[0] == pd.Timestamp("2020-07-01 01:00") and h[-1] == pd.Timestamp("2020-07-03")
    t3 = base.expected_times("2020-07-01", "2020-07-02", "3h")
    assert len(t3) == 16 and t3[0] == pd.Timestamp("2020-07-01 03:00") and t3[-1] == pd.Timestamp("2020-07-03")


@pytest.mark.parametrize("start,end,n", [
    ("2024-02-28", "2024-03-01", 72),      # leap year: 29 February counted
    ("2023-02-28", "2023-03-01", 48),      # not a leap year
    ("2020-12-31", "2021-01-01", 48),      # change of year
    ("2020-07-31", "2020-08-01", 48),      # change of month
])
def test_calendar_edges(start, end, n):
    assert len(base.expected_times(start, end, "1h")) == n


def test_full_time_stamps_are_inclusive():
    t = base.expected_times("2020-07-01 06:00", "2020-07-01 12:00", "3h")
    assert list(t) == list(pd.to_datetime(["2020-07-01 06:00", "2020-07-01 09:00", "2020-07-01 12:00"]))


def test_problems_name_what_is_missing():
    exp = base.expected_times("2020-07-01", "2020-07-02", "1h")
    assert base.coverage_problems(exp, exp) == []
    no_last = base.coverage_problems(exp[:-1], exp)
    assert any("ends at" in p for p in no_last) and any("1 of 48" in p for p in no_last)
    no_first = base.coverage_problems(exp[1:], exp)
    assert any("starts at" in p for p in no_first)
    gap = base.coverage_problems(exp.delete(30), exp)
    assert any("2020-07-02..2020-07-02" in p for p in gap)          # the incomplete day is named
    dup = base.coverage_problems(exp.append(exp[[5]]).sort_values(), exp)
    assert any("duplicated" in p for p in dup)


def test_local_file_shorter_than_the_period_fails(tmp_path):
    f = chm14_file(tmp_path / "f.nc")                    # 2020-06-30 00:00 .. 2020-07-02 23:00
    with pytest.raises(ValueError, match="Incomplete period.*ends at 2020-07-02 23:00"):
        local.fetch(f, "hres_mbcn_courard", start="2020-07-01", end="2020-07-02")
    ok = local.fetch(f, "hres_mbcn_courard", start="2020-07-01", end="2020-07-01").ds
    assert ok.attrs["time_coverage_start"] == "2020-07-01T00:00:00"
    assert ok.attrs["time_coverage_end"] == "2020-07-02T00:00:00"
    assert ok.attrs["time_coverage_resolution"] == "PT1H"


def test_validator_rejects_a_dataset_that_lost_steps(tmp_path):
    ds = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard",
                     start="2020-07-01", end="2020-07-01").ds
    assert not validate(ds).errors
    short = ds.isel(time=slice(0, -1))                   # regular, but the last interval is gone
    msgs = [e.message for e in validate(short).errors]
    assert any("not complete" in m and "ends at" in m for m in msgs)
