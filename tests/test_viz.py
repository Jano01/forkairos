"""forkairos.viz: geometry of the cells, statistics and their time convention, the data left
untouched, reproducible specs and the export formats. Synthetic files, no network."""
from __future__ import annotations

import hashlib
import json

import numpy as np
import pandas as pd
import pytest
import xarray as xr

pytest.importorskip("matplotlib")

from forkairos.viz import i18n, scene as sc, stats
from forkairos.viz.source import open_source
from forkairos.viz.spec import FigureSpec, PanelSpec

LCC = ("+proj=lcc +lat_1=-5.0 +lat_2=-40.0 +lat_0=-22.0 +lon_0=-58.0 +x_0=0 +y_0=0 "
       "+a=6370000.0 +b=6370000.0 +units=m +no_defs")


def _md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def lambert_file(path, nt=72, ny=6, nx=5, start="2020-07-01 01:00"):
    """A small intermediate file on a WRF-SAAG-like Lambert grid (4 km)."""
    from pyproj import Transformer
    x = -1_100_000.0 + 4000.0 * np.arange(nx)
    y = -1_300_000.0 + 4000.0 * np.arange(ny)
    XX, YY = np.meshgrid(x, y)
    lon, lat = Transformer.from_crs(LCC, "EPSG:4326", always_xy=True).transform(XX, YY)
    t = pd.date_range(start, periods=nt, freq="h")
    rng = np.random.default_rng(0)
    tas = 273.15 + rng.normal(0, 3, (nt, ny, nx))
    pr = np.full((nt, ny, nx), 1.0 / 3600.0)            # 1 mm/h everywhere
    ds = xr.Dataset(
        {"tas": (("time", "y", "x"), tas, {"units": "K", "cell_methods": "time: point"}),
         "pr": (("time", "y", "x"), pr, {"units": "kg m-2 s-1", "cell_methods": "time: mean"}),
         "sfcWindDir": (("time", "y", "x"), np.where(np.arange(nt)[:, None, None] % 2 == 0, 350.0, 20.0)
                        * np.ones((nt, ny, nx)), {"units": "degree"}),
         "orog": (("y", "x"), 1000.0 + 10 * XX / 4000.0, {"units": "m"})},
        coords={"time": t, "y": y, "x": x, "lat": (("y", "x"), lat), "lon": (("y", "x"), lon)},
        attrs={"forkairos_format": "2", "crs": LCC, "product": "WRF-SAAG current climate (test; doi:10.5065/6XQW-ZB02)",
               "forkairos_write_id": "abc"})
    ds.to_netcdf(path)
    return path


def chm_file(path, nt=48):
    lat = np.array([-33.6, -33.56, -33.52])
    lon = np.array([-70.0, -69.96])
    t = pd.date_range("2020-07-01 01:00", periods=nt, freq="h")
    sh = (nt, 3, 2)
    ds = xr.Dataset({"t": (("time", "latitude", "longitude"), np.full(sh, -3.0), {"units": "C"}),
                     "rh": (("time", "latitude", "longitude"), np.full(sh, 80.0), {"units": "%"}),
                     "p": (("time", "latitude", "longitude"), np.full(sh, 2.0), {"units": "mm/hr"})},
                    coords={"time": t, "latitude": lat, "longitude": lon},
                    attrs={"title": "CHM forcing (forkairos)", "product": "WRF-SAAG current climate (test)"})
    ds.to_netcdf(path)
    return path


# ----------------------------------------------------------------------------- geometry

def test_cell_corners_are_the_native_edges(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    with open_source(f) as src:
        assert src.grid == "projected" and "4 km Lambert" in src.grid_label
        g = sc.grid_of(src, src.crs)                       # native: exact rectangles
        assert g.exact
        x, y = src.axes()
        np.testing.assert_allclose(g.X[0], np.r_[x - 2000.0, x[-1] + 2000.0])
        np.testing.assert_allclose(g.Y[:, 0], np.r_[y - 2000.0, y[-1] + 2000.0])
        u = sc.grid_of(src, "EPSG:32719")                  # UTM: the same corners, transformed
        back = sc.transformer("EPSG:32719", src.crs).transform(u.X, u.Y)
        np.testing.assert_allclose(back[0], g.X, atol=1e-6)
        np.testing.assert_allclose(back[1], g.Y, atol=1e-6)


def test_straight_side_close_to_true_edge(tmp_path):
    """Between two transformed corners, the true (curved) Lambert edge departs < 1 m."""
    f = lambert_file(tmp_path / "w.nc")
    with open_source(f) as src:
        g = sc.grid_of(src, "EPSG:32719")
        tr = sc.transformer(src.crs, "EPSG:32719")
        xe = g.native_x_edges
        ye = g.native_y_edges[0]
        xs = np.linspace(xe[0], xe[1], 50)
        px, py = tr.transform(xs, np.full_like(xs, ye))
        a, b = np.array([g.X[0, 0], g.Y[0, 0]]), np.array([g.X[0, 1], g.Y[0, 1]])
        d = np.abs(np.cross(b - a, np.c_[px, py] - a)) / np.linalg.norm(b - a)
        assert d.max() < 1.0


def test_latlon_edges_match_regrid(tmp_path):
    from forkairos.regrid import _edges
    f = chm_file(tmp_path / "c.nc")
    with open_source(f) as src:
        assert src.kind == "chm" and src.grid == "latlon"
        g = sc.grid_of(src, "EPSG:4326")
        np.testing.assert_allclose(g.native_y_edges, _edges(src.ds["lat"].values))
        np.testing.assert_allclose(g.native_x_edges, _edges(src.ds["lon"].values))


# ----------------------------------------------------------------------------- statistics

def test_flux_sum_and_interval_convention(tmp_path):
    f = lambert_file(tmp_path / "w.nc", nt=72)              # 01:00 day 1 .. 00:00 day 4
    with open_source(f) as src:
        day = stats.statistic(src, "pr", "sum", "2020-07-01", "2020-07-02")
        assert day.units == "mm" and day.steps == 24         # stamps 01:00 .. 00:00 of the next day
        np.testing.assert_allclose(day.values, 24.0)
        assert day.start == pd.Timestamp("2020-07-01") and day.end == pd.Timestamp("2020-07-02")
        inst = stats.instant(src, "pr", "2020-07-02 00:00")
        np.testing.assert_allclose(inst.values, 1.0)          # mm/h
        assert inst.start == pd.Timestamp("2020-07-01 23:00")


def test_flux_sum_matches_app_series(tmp_path):
    from forkairos.app import core
    f = lambert_file(tmp_path / "w.nc", nt=72)
    ds = xr.open_dataset(f)
    ds["pr"] = ds["pr"] * (1 + 0.1 * np.arange(72))[:, None, None]
    ds.load().to_netcdf(tmp_path / "v.nc")
    with open_source(tmp_path / "v.nc") as src:
        m = stats.statistic(src, "pr", "sum", "2020-07-02", "2020-07-03")
        s = core.series(xr.open_dataset(tmp_path / "v.nc").load(), "pr", "D", "mean")
        assert np.isclose(float(np.nanmean(m.values)), float(s.loc["2020-07-02"]))


def test_state_statistics(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    with open_source(f) as src:
        ds = xr.open_dataset(f)
        sel = ds["tas"].sel(time=slice("2020-07-01", "2020-07-01 23:00")) - 273.15
        for stat, ref in (("mean", sel.mean("time")), ("min", sel.min("time")), ("max", sel.max("time")),
                          ("std", sel.std("time"))):
            got = stats.statistic(src, "tas", stat, "2020-07-01", "2020-07-02", block=5)
            np.testing.assert_allclose(got.values, ref.values, rtol=1e-9, atol=1e-9)
            assert got.units == "°C"


def test_statistics_refused_by_nature(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    with open_source(f) as src:
        with pytest.raises(ValueError, match="not a statistic"):
            stats.statistic(src, "tas", "sum", "2020-07-01", "2020-07-02")
        with pytest.raises(ValueError, match="not a statistic"):
            stats.statistic(src, "sfcWindDir", "mean", "2020-07-01", "2020-07-02")


def test_circular_mean_across_north(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    with open_source(f) as src:
        d = stats.statistic(src, "sfcWindDir", "circmean", "2020-07-01 01:00", "2020-07-02 01:00")
        np.testing.assert_allclose(d.values, 5.0, atol=1e-6)


def test_missing_value_gives_no_total(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    ds = xr.open_dataset(f).load()
    ds["pr"][5, 2, 3] = np.nan
    ds.to_netcdf(tmp_path / "m.nc")
    with open_source(tmp_path / "m.nc") as src:
        tot = stats.statistic(src, "pr", "sum", "2020-07-01", "2020-07-02")
        assert np.isnan(tot.values[2, 3]) and tot.incomplete_cells == 1
        assert np.isfinite(np.delete(tot.values.ravel(), 2 * 5 + 3)).all()


def test_reads_by_blocks(tmp_path, monkeypatch):
    f = lambert_file(tmp_path / "w.nc", nt=200)
    seen = []
    real = stats._read
    monkeypatch.setattr(stats, "_read", lambda s, i, a, b: seen.append(b - a) or real(s, i, a, b))
    with open_source(f) as src:
        stats.statistic(src, "tas", "mean", "2020-07-01", "2020-07-09", block=24)
        assert max(seen) <= 24
        seen.clear()
        stats.instant(src, "tas", "2020-07-03 05:00")
        assert seen == [1]


def test_chm_amount(tmp_path):
    f = chm_file(tmp_path / "c.nc")
    with open_source(f) as src:
        assert src.variables["p"].canonical == "pr" and src.variables["p"].nature == "amount"
        tot = stats.statistic(src, "p", "sum", "2020-07-01", "2020-07-02")
        np.testing.assert_allclose(tot.values, 48.0)              # 2 mm per hour step, 24 steps
        assert src.variables["t"].canonical == "tas" and src.variables["t"].units == "°C"


def test_frames_limit(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    with open_source(f) as src:
        with pytest.raises(ValueError, match="exceed the limit"):
            stats.frames(src, "tas", "2020-07-01", "2020-07-03", max_frames=10)
        fr = stats.frames(src, "pr", "2020-07-01", "2020-07-03", every="D", stat="sum", max_frames=10)
        assert len(fr) == 2 and all(np.allclose(x.values, 24.0) for x in fr)


# ----------------------------------------------------------------------------- scene and colour

def test_shared_scale_compatibility(tmp_path):
    w = lambert_file(tmp_path / "w.nc")
    c = chm_file(tmp_path / "c.nc")
    spec = FigureSpec(panels=[PanelSpec(source=str(w), variable="tas", time="2020-07-01 05:00"),
                              PanelSpec(source=str(c), variable="t", time="2020-07-01 05:00")],
                      axes="none", metadata=False)
    s = sc.build(spec)
    try:
        assert s.shared is not None                                 # same quantity, same units
        assert any("grillas distintas" in w_ for w_ in s.warnings)  # but said to be a visual comparison
    finally:
        s.close()
    spec.panels[1] = PanelSpec(source=str(w), variable="pr", time="2020-07-01 05:00")
    s = sc.build(spec)
    try:
        assert s.shared is None and any("no comparables" in w_ for w_ in s.warnings)
    finally:
        s.close()


def test_diverging_scale_is_symmetric(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    spec = FigureSpec(panels=[PanelSpec(source=str(f), variable="tas", start="2020-07-01", end="2020-07-02",
                                        stat="mean")], axes="none")
    s = sc.build(spec)
    try:
        cs = s.shared
        assert cs.kind == "diverging" and cs.centre == 0.0 and np.isclose(-cs.vmin, cs.vmax)
    finally:
        s.close()


def test_labels_in_both_languages():
    from forkairos.app import core
    for v, (label, *_rest) in core.DISPLAY.items():
        assert i18n.variable(v, "es") == label
        assert i18n.variable(v, "en") and i18n.variable(v, "en") != v
    assert i18n.text("missing", "en") == "No data"


# ----------------------------------------------------------------------------- export

@pytest.mark.parametrize("fmt", [".png", ".svg", ".pdf"])
def test_export_formats_with_metadata(tmp_path, fmt):
    from forkairos.viz import render_mpl
    f = lambert_file(tmp_path / "w.nc")
    before = _md5(f)
    spec = FigureSpec(panels=[PanelSpec(source=str(f), variable="tas", time="2020-07-01 05:00")],
                      representation="continuous", dpi=80, width_mm=90)
    out = tmp_path / f"fig{fmt}"
    render_mpl.save(spec, out)
    assert out.stat().st_size > 1000
    assert _md5(f) == before                                  # the data file is not touched
    data = out.read_bytes()
    assert b"WRF-SAAG" in data or fmt == ".pdf"
    if fmt == ".png":
        from PIL import Image
        info = Image.open(out).info
        assert "forkairos" in info["Software"] and "Interpolaci" in info["Description"]
    if fmt == ".svg":
        assert b"<dc:title>" in data
    spec_file = out.with_suffix(".spec.json")
    d = json.loads(spec_file.read_text(encoding="utf-8"))
    assert d["panels"][0]["source"] == "w.nc"                 # relative to the figure
    assert d["record"]["inputs"][0]["write_id"] == "abc"
    assert d["record"]["forkairos_version"]


def test_spec_reproduces_the_figure(tmp_path):
    from PIL import Image
    from forkairos.viz import render_mpl
    f = lambert_file(tmp_path / "w.nc")
    spec = FigureSpec(panels=[PanelSpec(source=str(f), variable="pr", start="2020-07-01", end="2020-07-02",
                                        stat="sum")], dpi=80, width_mm=90, lang="en", style="outreach")
    render_mpl.save(spec, tmp_path / "a.png")
    again = FigureSpec.from_json(tmp_path / "a.spec.json")
    assert sc.check_record(again) == []
    render_mpl.save(again, tmp_path / "b.png", write_spec=False)
    a = np.asarray(Image.open(tmp_path / "a.png"))
    b = np.asarray(Image.open(tmp_path / "b.png"))
    assert a.shape == b.shape and np.array_equal(a, b)


def test_gif_has_fixed_scale(tmp_path):
    from PIL import Image
    from forkairos.viz import render_mpl
    f = lambert_file(tmp_path / "w.nc")
    spec = FigureSpec(panels=[PanelSpec(source=str(f), variable="tas", start="2020-07-01 00:00",
                                        end="2020-07-01 06:00")], dpi=50, width_mm=80, fps=2)
    rec = render_mpl.save(spec, tmp_path / "a.gif")
    assert rec["frames"] == 5                                  # stamps 01:00 .. 05:00 in [00:00, 06:00)
    assert Image.open(tmp_path / "a.gif").n_frames == 5
    vals = np.concatenate([stats.instant(open_source(f), "tas", t).values.ravel()
                           for t in pd.date_range("2020-07-01 01:00", periods=5, freq="h")])
    assert rec["fixed_color"]["vmin"] <= vals.min() and rec["fixed_color"]["vmax"] >= vals.max()


def test_unknown_settings_refused():
    with pytest.raises(ValueError, match="unknown figure settings"):
        FigureSpec.from_dict({"panels": [], "colour": "red"})


def test_cli_figure(tmp_path):
    from forkairos import cli
    from forkairos.viz import render_mpl
    f = lambert_file(tmp_path / "w.nc")
    spec = FigureSpec(panels=[PanelSpec(source=str(f), variable="tas", time="2020-07-01 05:00")], dpi=60, width_mm=80)
    render_mpl.save(spec, tmp_path / "a.png")
    assert cli.main(["figure", str(tmp_path / "a.spec.json"), "-o", str(tmp_path / "b.svg"), "--lang", "en"]) == 0
    assert b"Source: WRF-SAAG" in (tmp_path / "b.svg").read_bytes()


def test_representation_per_panel_and_temperature_centre(tmp_path):
    f = lambert_file(tmp_path / "w.nc")
    ds = xr.open_dataset(f).load()
    ds["tas"] = ds["tas"] - 15.0                          # every value below 0 °C
    ds.to_netcdf(tmp_path / "cold.nc")
    spec = FigureSpec(panels=[PanelSpec(source=str(tmp_path / "cold.nc"), variable="tas", time="2020-07-01 05:00"),
                              PanelSpec(source=str(tmp_path / "cold.nc"), variable="tas", time="2020-07-01 05:00",
                                        representation="continuous")], axes="none")
    s = sc.build(spec)
    try:
        assert sc.representation(s.panels[0], spec) == "cells"
        assert sc.representation(s.panels[1], spec) == "continuous"
        assert any("Interpolación gráfica" in f_ and "(b)" in f_ for f_ in s.footer)
        cs = s.shared                                     # 0 °C stays the neutral centre
        assert cs.centre == 0.0 and np.isclose(-cs.vmin, cs.vmax) and cs.vmax > 0
    finally:
        s.close()


def test_plotly_cells_are_native_rectangles(tmp_path):
    from forkairos.viz import render_plotly
    w = lambert_file(tmp_path / "w.nc")
    c = chm_file(tmp_path / "c.nc")
    spec = FigureSpec(panels=[PanelSpec(source=str(w), variable="tas", time="2020-07-01 05:00"),
                              PanelSpec(source=str(c), variable="t", time="2020-07-01 05:00")])
    s = sc.build(spec)
    try:
        fr = [stats.frames(p.source, p.spec.variable, "2020-07-01", "2020-07-01 06:00") for p in s.panels]
        fig = render_plotly.figure(s, frames=fr)
        heat = [t for t in fig.data if t.type == "heatmap" and t.customdata is not None]
        for p, h in zip(s.panels, heat):
            g = sc.grid_of(p.source, p.source.crs)
            k = 1 / 1000 if p.source.grid == "projected" else 1
            np.testing.assert_allclose(h.x, np.sort(g.native_x_edges) * k)
            np.testing.assert_allclose(h.y, np.sort(g.native_y_edges) * k)
            assert (h.zmin, h.zmax) == (s.shared.vmin, s.shared.vmax)
        assert len(fig.frames) == 5
    finally:
        s.close()


def test_app_tab(tmp_path):
    st_testing = pytest.importorskip("streamlit.testing.v1")
    from pathlib import Path as P
    from forkairos.app import core
    f = lambert_file(tmp_path / "w.nc")
    at = st_testing.AppTest.from_file(str(P(core.__file__).with_name("ui.py")), default_timeout=120)
    at.run()
    at.sidebar.text_input[0].set_value(str(tmp_path)).run()
    at.session_state["result"] = (str(f), *core.open_result(f))
    at.run()
    assert not at.exception, at.exception
    next(s for s in at.selectbox if s.label == "Qué mostrar").set_value("mean").run()
    assert not at.exception, at.exception
    next(b for b in at.button if b.label == "Exportar la figura").click().run()
    assert not at.exception, at.exception
    assert (tmp_path / "figuras" / "figura.png").exists()
    assert (tmp_path / "figuras" / "figura.spec.json").exists()
