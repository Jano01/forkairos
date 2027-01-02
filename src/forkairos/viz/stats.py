"""One instant, or a statistic over an interval, of a variable: a 2D field in display units.

Time convention (the same as :func:`forkairos.app.core.series`): a value of nature ``mean``,
``flux`` or ``amount`` covers the interval that **ends** at its stamp, ``(t - step, t]``; so
the period ``[start, end)`` takes the values whose interval starts in it (the 00:00 value
belongs to the previous day). A ``state`` or a ``direction`` is the value at its stamp, taken
when the stamp is in ``[start, end)``. CR2MET daily values are labelled with their day.

Statistics admitted by each nature (:data:`forkairos.viz.source.STATS`): an accumulation only
for precipitation-like variables (in mm); a circular mean only for a direction; no sum of a
temperature, a humidity or a radiation. A cell with a missing value in the interval gets no
statistic (NaN), and is counted, so a partial sum is never shown as a total.

The data are read in blocks of ``block`` time steps: memory does not grow with the period.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from forkairos.viz.source import Source, VarInfo

STAT_NAMES = ("instant", "sum", "mean", "min", "max", "std", "circmean")


@dataclass
class Field:
    """A 2D field ready to draw: values (ny, nx) in display units, as the grid is in the file."""
    values: np.ndarray
    variable: VarInfo
    stat: str                          # instant or one of STAT_NAMES
    units: str
    start: pd.Timestamp | None         # what the field covers (interval [start, end) or the instant)
    end: pd.Timestamp | None
    steps: int                         # time steps used
    incomplete_cells: int = 0          # cells left NaN because a value was missing in the interval
    stamp: pd.Timestamp | None = None  # the file's stamp, for an instant

    @property
    def missing(self) -> np.ndarray:
        return ~np.isfinite(self.values)


def _steps_seconds(src: Source) -> float:
    step = src.step
    return step.total_seconds() if step is not None else 3600.0


def select(src: Source, info: VarInfo, start, end) -> tuple[int, int]:
    """Index range [i0, i1) of the stamps that the period ``[start, end)`` takes."""
    t = src.times
    if t is None:
        raise ValueError(f"{info.name} has no time dimension")
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    if end <= start:
        raise ValueError("the period must end after it starts")
    key = t
    if info.interval and not src.daily_labels:
        key = t - src.step                       # the start of each interval
    inside = np.flatnonzero((key >= start) & (key < end))
    if inside.size == 0:
        raise ValueError(f"no value of {info.name} in [{start}, {end}) (file: {t[0]} .. {t[-1]})")
    if np.any(np.diff(inside) != 1):
        raise ValueError("the time axis is not sorted")
    return int(inside[0]), int(inside[-1]) + 1


def _read(src: Source, info: VarInfo, i0: int, i1: int) -> np.ndarray:
    da = src.ds[info.name]
    other = [d for d in da.dims if d not in ("time", src.ydim, src.xdim)]
    if other:
        da = da.isel({d: 0 for d in other})
    block = da.isel(time=slice(i0, i1)).transpose("time", src.ydim, src.xdim).values
    return np.asarray(block, dtype="f8")


def instant(src: Source, variable: str, time) -> Field:
    """The field at the stamp nearest ``time`` (an interval value is labelled with its interval)."""
    info = src.variables[variable]
    if info.nature == "static":
        v = np.asarray(src.ds[variable].transpose(src.ydim, src.xdim).values, "f8")
        if "time" in src.ds[variable].dims:
            v = v[0]
        return Field(info.convert(v) if info.convert else v, info, "instant", info.units, None, None, 0)
    t = src.times
    i = int(t.get_indexer([pd.Timestamp(time)], method="nearest")[0])
    v = _read(src, info, i, i + 1)[0]
    v = info.convert(v) if info.convert else v
    stamp = t[i]
    if info.interval and not src.daily_labels:
        start, end = stamp - src.step, stamp
    else:
        start, end = stamp, stamp
    return Field(v, info, "instant", info.units, start, end, 1, stamp=stamp)


def statistic(src: Source, variable: str, stat: str, start, end, block: int = 744) -> Field:
    """``stat`` of ``variable`` over ``[start, end)``, cell by cell, read by blocks."""
    info = src.variables[variable]
    if stat not in info.stats:
        allowed = ", ".join(info.stats) or "ninguno"
        raise ValueError(f"{stat!r} is not a statistic of {variable} ({info.nature}); admitted: {allowed}")
    i0, i1 = select(src, info, start, end)
    ny, nx = src.shape()
    n = np.zeros((ny, nx))
    bad = np.zeros((ny, nx), bool)
    s = np.zeros((ny, nx))
    ss = np.zeros((ny, nx))
    lo = np.full((ny, nx), np.inf)
    hi = np.full((ny, nx), -np.inf)
    ref = None
    for a in range(i0, i1, block):
        x = _read(src, info, a, min(a + block, i1))
        finite = np.isfinite(x)
        bad |= ~finite.all(0)
        if info.nature == "direction":
            r = np.deg2rad(np.where(finite, x, 0.0))
            s += np.sin(r).sum(0)
            ss += np.cos(r).sum(0)
            n += finite.sum(0)
            continue
        x = info.convert(x) if info.convert else x              # display units (a rate for flux/amount)
        if ref is None:                                         # shift for a stable variance
            with np.errstate(all="ignore"):
                ref = np.nan_to_num(np.nanmean(x, 0))
        xs = np.where(finite, x - ref, 0.0)
        s += xs.sum(0)
        ss += (xs * xs).sum(0)
        n += finite.sum(0)
        lo = np.minimum(lo, np.where(finite, x, np.inf).min(0))
        hi = np.maximum(hi, np.where(finite, x, -np.inf).max(0))
    steps = i1 - i0
    with np.errstate(all="ignore"):
        if info.nature == "direction":
            out = np.rad2deg(np.arctan2(s, ss)) % 360.0
            out[np.hypot(s, ss) < 1e-9 * np.maximum(n, 1)] = np.nan      # vectors that cancel: undefined
            units = info.units
        elif stat == "mean":
            out, units = ref + s / n, info.units
        elif stat == "std":
            m = s / n
            out, units = np.sqrt(np.maximum(ss / n - m * m, 0.0)), info.units
        elif stat == "min":
            out, units = lo, info.units
        elif stat == "max":
            out, units = hi, info.units
        elif stat == "sum":
            # the mean rate (mm h-1) times the hours covered: the depth over the period (mm)
            hours = _steps_seconds(src) / 3600.0
            out, units = (ref + s / n) * n * hours, info.sum_units or info.units
        else:
            raise ValueError(stat)
    out = np.where(bad | (n == 0), np.nan, out)
    t = src.times
    if info.interval and not src.daily_labels:
        p0, p1 = t[i0] - src.step, t[i1 - 1]
    else:                                   # states: the stamps in [start, end), shown as that period
        p0 = t[i0]
        p1 = t[i1 - 1] + (src.step if src.step is not None else pd.Timedelta(0))
    return Field(out, info, stat, units, p0, p1, steps, int((bad & (n > 0)).sum()))


def frames(src: Source, variable: str, start, end, every: str | None = None, stat: str = "mean",
           max_frames: int | None = None):
    """The fields of an animation: each stamp in ``[start, end)``, or one ``stat`` per
    ``every`` (a pandas frequency such as ``"D"``). Refuses more than ``max_frames``."""
    info = src.variables[variable]
    if every is None:
        i0, i1 = select(src, info, start, end)
        n = i1 - i0
        if max_frames is not None and n > max_frames:
            raise ValueError(f"{n} frames exceed the limit of {max_frames}: shorten the period, aggregate "
                             "(every='D') or raise max_frames")
        return [instant(src, variable, src.times[i]) for i in range(i0, i1)]
    edges = pd.date_range(pd.Timestamp(start), pd.Timestamp(end), freq=every)
    if len(edges) < 2 or edges[-1] < pd.Timestamp(end):
        edges = edges.append(pd.DatetimeIndex([pd.Timestamp(end)]))
    n = len(edges) - 1
    if max_frames is not None and n > max_frames:
        raise ValueError(f"{n} frames exceed the limit of {max_frames}: shorten the period or raise max_frames")
    return [statistic(src, variable, stat, a, b) for a, b in zip(edges[:-1], edges[1:])]
