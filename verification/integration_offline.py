"""Offline end-to-end checks of forkairos on cached real data (verification/README.md).

The network is blocked inside this process: every case must run from the caches already on
disk. Data locations come from a JSON file (see local_data.example.json); nothing is
downloaded and no data is part of the repository.

    python verification/integration_offline.py local_data.json OUT_DIR [case,case,...]

Cases: yeso, hres, toro, toro_sep, old. Writes OUT_DIR/<case>/... and OUT_DIR/summary.json
(absolute paths replaced by <data>/<out>, so it can be kept in verification/results/).
Run from the repository root with forkairos importable (pip install -e . or PYTHONPATH=src).
"""
import json
import shutil
import socket
import sys
import time
import traceback
import tracemalloc
from pathlib import Path


def _no_network(*a, **k):
    raise RuntimeError("network blocked in the offline integration run")


socket.socket.connect = _no_network
socket.create_connection = _no_network

import geopandas as gpd  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402

from forkairos import Domain, io, schema  # noqa: E402
from forkairos.adapters import era5_arco, local  # noqa: E402
from forkairos.app import core  # noqa: E402
from forkairos.scaling import ScalingOptions, Target, coverage, downscale, downscale_to_file  # noqa: E402
from forkairos.writers import chm, musa  # noqa: E402

CFG = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
OUT = Path(sys.argv[2])
CASES = sys.argv[3].split(",") if len(sys.argv) > 3 else ["yeso", "hres", "old", "toro", "toro_sep"]
P = {k: Path(v) for k, v in CFG.items() if isinstance(v, str)}
BOX = tuple(CFG.get("yeso_box_32719", (410000, 6281000, 420000, 6291000)))   # SPTC D-011
summary = {}


def same(a: xr.Dataset, b: xr.Dataset, exact=True) -> list[str]:
    """Differences in data, dimensions, coordinates and attributes (empty: the same)."""
    diff = []
    if set(a.variables) != set(b.variables):
        diff.append(f"variables {sorted(set(a.variables) ^ set(b.variables))}")
    if dict(a.sizes) != dict(b.sizes):
        diff.append(f"sizes {dict(a.sizes)} vs {dict(b.sizes)}")
    for v in set(a.variables) & set(b.variables):
        x, y = a[v].values, b[v].values
        if x.shape != y.shape:
            diff.append(f"{v} shape")
            continue
        if x.dtype.kind in "fc":
            ok = np.array_equal(x, y, equal_nan=True) if exact else np.allclose(x, y, rtol=1e-6, equal_nan=True)
        else:
            ok = bool((x == y).all())
        if not ok:
            diff.append(f"{v} values")
        if a[v].attrs != b[v].attrs:
            diff.append(f"{v} attrs")
        if a[v].dims != b[v].dims:
            diff.append(f"{v} dims")
    if a.attrs != b.attrs:
        diff.append(f"global attrs {set(a.attrs.items()) ^ set(b.attrs.items())}")
    return diff


def run(name, fn):
    if name not in CASES:
        return
    t0 = time.time()
    try:
        summary[name] = fn()
        summary[name]["ok"] = True
    except Exception as e:  # noqa: BLE001
        summary[name] = {"ok": False, "error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc()[-2000:]}
    summary[name]["seconds"] = round(time.time() - t0, 1)
    print(f"[{name}] {summary[name].get('ok')} in {summary[name]['seconds']} s", flush=True)


def arco_cached(dom, start, end, levels):
    """era5_arco from the cache only. Caches written before F02 lack the file with the
    closing stamp end+1 00:00 alone; that stamp is in the cached whole-day file of end+1,
    used instead (the period selection keeps only the stamps of the period)."""
    reqs = era5_arco.plan(dom, start, end, pressure_levels=levels, cache_dir=P["arco_cache"])
    for r in reqs:
        whole = r.target.with_name(r.target.name.replace("_00h", ""))
        if "_00h_" in r.target.name and not r.target.exists() and whole.exists():
            r.target = whole
    absent = [r.target.name for r in reqs if not r.target.exists()]
    if absent:
        raise FileNotFoundError(f"not cached: {absent[:4]}")
    return era5_arco.from_files(reqs, domain=None, start=start, end=end)


def toro_domain():
    gdf = gpd.read_file(P["toro_basin"])
    return Domain(gdf=gdf, buffer_km=CFG.get("toro_buffer_km", 5.0), name="RioToro")


def toro_grid(res):
    grid = core.musa_grid(res, P["toro_dem"], 500.0)
    return grid, Target.from_dem(str(P["toro_dem"]), grid["bounds"], 500.0, horizon_buffer_m=grid["horizon_buffer_m"])


# ------------------------------------------------------------------- El Yeso, ERA5 ARCO
def yeso():
    out = OUT / "yeso"
    out.mkdir(parents=True, exist_ok=True)
    dom = Domain.from_bbox(BOX, crs="EPSG:32719", name="yeso_cabecera_D011")
    dom.gdf.to_file(out / "basin.gpkg", driver="GPKG")
    r = {}
    f = arco_cached(dom, "2020-07-01", "2020-07-06", [700, 600, 500])
    rep = schema.validate(f.ds)
    r["fetch"] = {"sizes": dict(f.ds.sizes), "vars": sorted(f.ds.data_vars), "validation": [str(i) for i in rep.issues],
                  "coverage": [f.ds.attrs.get(k) for k in schema.COVERAGE_ATTRS],
                  "hur_basis": f.ds.attrs.get("forkairos_hur_basis"),
                  "hurs_basis": f.ds.attrs.get("forkairos_hurs_basis")}
    p = io.write_intermediate(f.ds, out / "native.nc", f.provenance)
    r["roundtrip_native"] = same(io.open_intermediate(p).load(), f.ds.astype({v: "float32" for v in f.ds.data_vars}),
                                 exact=False)
    tg = Target.from_dem(str(P["yeso_dem"]), BOX, 200.0)
    r["coverage_edge_fraction"] = coverage(f.ds, tg)["edge_fraction"]
    opts = ScalingOptions(model="fsm2", chunk_days=2, rlds_method="auto")   # the correction path, as recorded
    scaled, prov = downscale(f.ds, tg, opts)
    rep = schema.validate(scaled, require=musa.REQUIRED)
    dec = {d.variable: d for d in prov.scaling}
    r["scaled"] = {"sizes": dict(scaled.sizes), "methods": {k: d.method for k, d in dec.items()},
                   "validation": [str(i) for i in rep.issues],
                   "warnings": [n for n in prov.notes if "WARNING" in n],
                   "tas_range_K": [round(float(scaled.tas.min()), 2), round(float(scaled.tas.max()), 2)],
                   "rlds_range": [round(float(scaled.rlds.min()), 1), round(float(scaled.rlds.max()), 1)],
                   "hurs_min": round(float(scaled.hurs.min()), 2),
                   "pr_mass_ratio": dec["pr"].parameters.get("mass_ratio"),
                   "rlds_negative_cloud_term_fraction": dec["rlds"].parameters.get("negative_cloud_term_fraction"),
                   "history_tas": schema.history(scaled["tas"]), "history_rsds": schema.history(scaled["rsds"])}
    p1 = io.write_intermediate(scaled, out / "scaled_whole.nc", prov)
    p2, _ = downscale_to_file(f.ds, tg, out / "scaled_incremental.nc", opts)
    r["incremental_vs_whole"] = same(xr.open_dataset(p1, decode_coords=False).load(),
                                     xr.open_dataset(p2, decode_coords=False).load())
    f_b = arco_cached(dom, "2020-07-01", "2020-07-06", [700, 600, 500])         # again from the cache
    scaled_b, _ = downscale(f_b.ds, tg, opts)
    r["reproducible_native"] = same(f.ds, f_b.ds)
    r["reproducible_scaled"] = same(scaled, scaled_b)
    chm_path, chm_notes = core.export_chm(p, lapse="levels", out_dir=out / "chm")
    with xr.open_dataset(chm_path) as c:
        r["chm"] = {"file": chm_path.name, "vars": sorted(c.data_vars), "sizes": dict(c.sizes),
                    "notes": chm_notes[-4:]}
    try:
        chm.write(scaled, out / "chm_scaled.nc", prov)
        r["chm_refuses_scaled"] = False
    except ValueError as e:
        r["chm_refuses_scaled"] = str(e)[:160]
    files = musa.write(scaled, out / "musa" / "forcing", prov, freq="D", dem_path=out / "musa" / "DEM" / "DEM.nc",
                       overwrite=True)
    inside = np.zeros(scaled["orog"].shape, bool)
    inside[20:23, 20:23] = True                                                   # 9 cells for the MuSA run
    musa.write_mask(xr.DataArray(inside, dims=("y", "x"), coords={"y": scaled.y, "x": scaled.x}),
                    out / "musa" / "mask" / "mask.nc", "EPSG:32719")
    with xr.open_dataset(files[0]) as m:
        r["musa"] = {"files": len(files), "vars": sorted(m.data_vars), "sizes": dict(m.sizes),
                     "writer": {k: v for k, v in prov.config["writer"].items() if k in ("date_ini", "date_end")}}
    return r


# ------------------------------------------------------------------- HRES-MBCn (local)
def hres():
    out = OUT / "hres"
    out.mkdir(parents=True, exist_ok=True)
    dom = Domain.from_bbox(BOX, crs="EPSG:32719", name="yeso_cabecera_D011")
    r = {}
    f = local.fetch(P["hres"], "hres_mbcn_courard", dom, "2020-07-01", "2020-07-31")
    rep = schema.validate(f.ds)
    r["fetch"] = {"sizes": dict(f.ds.sizes), "vars": sorted(f.ds.data_vars), "validation": [str(i) for i in rep.issues],
                  "coverage": [f.ds.attrs.get(k) for k in schema.COVERAGE_ATTRS],
                  "history": {v: schema.history(f.ds[v]) for v in ("tas", "pr", "sfcWind", "rsds") if v in f.ds}}
    io.write_intermediate(f.ds, out / "native.nc", f.provenance)
    chm_p = chm.write(f.ds, out / "chm" / "forcing_chm.nc", f.provenance, lapse_rate=0.0065,
                      undefined_direction="persist")
    r["chm"] = {"file": chm_p.name}
    tg = Target.from_dem(str(P["yeso_dem"]), BOX, 200.0)
    scaled, prov = downscale(f.ds, tg, ScalingOptions(model="fsm2", rlds_parameterization="crawford_duchon"))
    rep = schema.validate(scaled, require=musa.REQUIRED)
    r["scaled"] = {"methods": {d.variable: d.method for d in prov.scaling}, "validation": [str(i) for i in rep.issues],
                   "history_tas": schema.history(scaled["tas"]), "warnings": [n for n in prov.notes if "WARNING" in n]}
    files = musa.write(scaled, out / "musa" / "forcing", prov, freq="MS", dem_path=out / "musa" / "DEM" / "DEM.nc",
                       overwrite=True)
    r["musa"] = {"files": [x.name for x in files]}
    return r


# ------------------------------------------------------------------- old (format 1) files
def old():
    r = {}
    for key in ("old_era5", "old_scaled", "old_app_result"):
        if key not in P:
            continue
        p = P[key]
        try:
            io.open_intermediate(p)
            r[key] = "opened (not refused)"
        except schema.IncompatibleFormat as e:
            r[key] = f"refused: {str(e)[:120]}"
        try:
            io.migrate_v1(p, OUT / "old" / (p.stem + "_v2.nc"))
            r[key + " migrate"] = "migrated"
        except Exception as e:  # noqa: BLE001
            r[key + " migrate"] = f"{type(e).__name__}: {str(e)[:160]}"
    return r


# ------------------------------------------------------------------- Río Toro, ERA5 ARCO, NASADEM
def toro():
    out = OUT / "toro"
    out.mkdir(parents=True, exist_ok=True)
    r = {}
    f = arco_cached(toro_domain(), "2026-04-01", "2026-09-29", [850, 750, 650, 550, 450])
    rep = schema.validate(f.ds)
    r["fetch"] = {"sizes": dict(f.ds.sizes), "validation": [str(i) for i in rep.issues],
                  "coverage": [f.ds.attrs.get(k) for k in schema.COVERAGE_ATTRS]}
    res = io.write_intermediate(f.ds, out / "result.nc", f.provenance)
    shutil.copy(P["toro_basin"], out / "basin.gpkg")
    grid, tg = toro_grid(res)
    opts = ScalingOptions(model="fsm2", rlds_method="auto")   # the correction path, as recorded
    src = io.open_intermediate(res)
    # April-August with the default longwave (September: case toro_sep)
    apr_aug = src.sel(time=slice(None, "2026-09-01T00:00")).assign_attrs(time_coverage_end="2026-09-01T00:00:00")
    tracemalloc.start()
    p_inc, prov_inc = downscale_to_file(apr_aug, tg, out / "scaled_apr_aug.nc", opts)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    with xr.open_dataset(p_inc) as d:
        rep = schema.validate(schema.cf_decode(d.load()), require=musa.REQUIRED)
        r["incremental_apr_aug"] = {"grid_cells": grid["cells"], "sizes": dict(d.sizes),
                                    "peak_MB_python": round(peak / 2**20, 1),
                                    "file_MB": round(p_inc.stat().st_size / 2**20, 1),
                                    "validation_errors": [str(i) for i in rep.errors],
                                    "methods": {x.variable: x.method for x in prov_inc.scaling}}
    # July: incremental against whole; the app's MuSA export (chunked) with 31- and 7-day chunks
    jul = src.sel(time=slice("2026-07-01T01:00", "2026-08-01T00:00")).assign_attrs(
        time_coverage_start="2026-07-01T00:00:00", time_coverage_end="2026-08-01T00:00:00")
    res_j = io.write_intermediate(jul, out / "jul" / "result.nc", f.provenance)
    shutil.copy(P["toro_basin"], out / "jul" / "basin.gpkg")
    whole, prov_w = downscale(io.open_intermediate(res_j), tg, opts)
    p_whole = io.write_intermediate(whole, out / "jul" / "scaled_whole.nc", prov_w)
    del whole
    p_ij, _ = downscale_to_file(io.open_intermediate(res_j), tg, out / "jul" / "scaled_incremental.nc", opts)
    r["july_incremental_vs_whole"] = same(xr.open_dataset(p_whole, decode_coords=False).load(),
                                          xr.open_dataset(p_ij, decode_coords=False).load())
    peaks, firsts = {}, {}
    for cd in (31, 7):
        tracemalloc.start()
        m = core.export_musa(res_j, dem_path=P["toro_dem"], resolution_m=500.0, out_dir=out / "jul" / f"musa_{cd}",
                             chunk_days=cd)
        peaks[cd] = round(tracemalloc.get_traced_memory()[1] / 2**20, 1)
        tracemalloc.stop()
        firsts[cd] = xr.open_dataset(m["files"][0]).load()
    r["musa_app_july"] = {"files": len(m["files"]), "active_cells": m["active_cells"],
                          "dates": [m["date_ini"], m["date_end"]], "dt": m["dt"],
                          "peak_MB_python_by_chunk_days": peaks,
                          "chunk_7_equals_31": same(firsts[31], firsts[7], exact=False) == []}
    return r


def toro_sep():
    """The known longwave limitation (manual, chapter 13): September with each rlds_method."""
    out = OUT / "toro"
    res = out / "result.nc"
    if not res.exists():
        raise FileNotFoundError("run the toro case first")
    src = io.open_intermediate(res)
    sep = src.sel(time=slice("2026-09-01T01:00", "2026-09-30T00:00")).assign_attrs(
        time_coverage_start="2026-09-01T00:00:00", time_coverage_end="2026-09-30T00:00:00")
    _, tg = toro_grid(res)
    r = {"source_rlds_min": round(float(sep.rlds.min()), 1)}
    for m in ("auto", "sky_view"):
        p = out / f"sep_{m}.nc"
        try:
            path, prov = downscale_to_file(sep, tg, p, ScalingOptions(model="fsm2", rlds_method=m))
            d = io.open_intermediate(path)
            r[m] = {"written": True, "rlds_range": [round(float(d.rlds.min()), 1), round(float(d.rlds.max()), 1)],
                    "method": {x.variable: x.method for x in prov.scaling}["rlds"]}
        except ValueError as e:
            r[m] = {"written": p.exists(), "partial_left": p.with_name(p.name + ".part").exists(),
                    "error": str(e)[:200]}
    return r


run("yeso", yeso)
run("hres", hres)
run("old", old)
run("toro", toro)
run("toro_sep", toro_sep)
text = json.dumps(summary, indent=2, ensure_ascii=False, default=str)
for k, v in sorted(P.items(), key=lambda kv: -len(str(kv[1]))):     # no local paths in the summary
    text = text.replace(str(v).replace("\\", "\\\\"), f"<{k}>").replace(str(v), f"<{k}>")
text = text.replace(str(OUT).replace("\\", "\\\\"), "<out>").replace(str(OUT), "<out>")
(OUT / "summary.json").write_text(text, encoding="utf-8")
print(json.dumps({k: (v.get("ok"), v.get("error")) for k, v in summary.items()}, indent=1, ensure_ascii=False))
