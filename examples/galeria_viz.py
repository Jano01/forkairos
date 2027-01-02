"""Example figures of forkairos.viz with the nine WRF-SAAG domains of the 2020-2021 hydrological year.

    PYTHONPATH=src python examples/galeria_viz.py [DATA] [OUT] [--only NAME ...]

DATA (default ``outputs/cuencas_2020-2021``) holds one folder per domain as the NLHPC job
left them: ``cuenca/*.gpkg``, ``trabajo/jobs/<job>/result.nc`` (intermediate format),
``chm/2020-2021/forcing_chm.nc`` and ``dem/dem_cop90.tif`` (``dem_cop30.tif`` for El Yeso).
The El Yeso basin outline is read from ``../SnowDA7/data/insumos/cuenca_yeso.gpkg`` (the
domain of that folder is the CHM mesh box). The ERA5 comparison needs the app job
``outputs/app/jobs/*_el_yeso_openmeteo-era5_*`` (July 2020).

Each figure is written with its ``.spec.json``: ``forkairos figure OUT/<name>.spec.json``
draws it again. Nothing is downloaded and no data file is written.
"""
from __future__ import annotations

import argparse
import glob
import sys
import time
from pathlib import Path

from forkairos.viz import render_mpl
from forkairos.viz.spec import FigureSpec, PanelSpec

DOMAINS = {
    "4301002_la_laguna": "La Laguna",
    "4311001_estero_derecho": "Estero Derecho",
    "5401003_juncal": "Juncal",
    "5704002_maipo_san_alfonso": "Maipo en San Alfonso",
    "5706001_olivares": "Olivares",
    "7303000_maule_los_banos": "Maule en Los Baños",
    "7350003_longavi": "Longaví",
    "8130001_renegado": "Renegado",
    "el_yeso_malla_chm": "El Yeso",
}
YESO_BASIN = "../SnowDA7/data/insumos/cuenca_yeso.gpkg"
HY = ("2020-04-01", "2021-04-01")


def files(data: Path, key: str) -> dict:
    d = data / key
    basin = YESO_BASIN if key.startswith("el_yeso") else next(iter(sorted((d / "cuenca").glob("*.gpkg"))))
    return {"result": glob.glob(str(d / "trabajo/jobs/*/result.nc"))[0], "chm": str(d / "chm/2020-2021/forcing_chm.nc"),
            "basin": str(basin), "domain": next(iter(sorted((d / "cuenca").glob("*.gpkg")))),
            "dem90": str(d / "dem/dem_cop90.tif"), "dem30": str(d / "dem/dem_cop30.tif")}


def figures(data: Path) -> dict[str, tuple[FigureSpec, list[str]]]:
    F = {k: files(data, k) for k in DOMAINS}
    y = F["el_yeso_malla_chm"]
    m = F["5704002_maipo_san_alfonso"]
    out = {}

    out["relieve_el_yeso"] = (FigureSpec(
        panels=[PanelSpec(basin=y["basin"], outline=str(y["domain"]), outline_name="Dominio de la malla CHM",
                          dem=y["dem30"], grid_overlay=y["result"], name="El Yeso")],
        relief="hypsometric_shaded", contour_interval=500, width_mm=120, pad_km=1,
        title="Cuenca del río El Yeso: relieve y celdas de WRF-SAAG (4 km, Lambert)"), [".png", ".pdf"])

    panels = [PanelSpec(source=F[k]["result"], variable="pr", start=HY[0], end=HY[1], stat="sum",
                        basin=F[k]["basin"], dem=F[k]["dem90"], name=n) for k, n in DOMAINS.items()]
    for mode in ("shared_scale", "individual"):
        out[f"pr_anual_9_cuencas_{mode}"] = (FigureSpec(
            panels=panels, extent_mode=mode, relief="contours", contour_interval=1000, ncols=3, width_mm=180,
            pad_km=4, axes="none", cell_outline=False,
            title="Precipitación acumulada WRF-SAAG, año hidrológico 2020-2021"), [".png", ".pdf"])

    out["tas_julio_celdas_continua"] = (FigureSpec(
        panels=[PanelSpec(source=m["result"], variable="tas", start="2020-07-01", end="2020-08-01", stat="mean",
                          basin=m["basin"], dem=m["dem90"], name="Maipo en San Alfonso", title="Celdas del producto"),
                PanelSpec(source=m["result"], variable="tas", start="2020-07-01", end="2020-08-01", stat="mean",
                          basin=m["basin"], dem=m["dem90"], name="Maipo en San Alfonso",
                          title="Interpolación gráfica (solo visual)", representation="continuous")],
        ncols=2, width_mm=180, relief="contours", contour_interval=1000, axes="latlon",
        title="Temperatura 2 m media de julio de 2020, Maipo en San Alfonso"), [".png"])

    out["tas_std_el_yeso"] = (FigureSpec(
        panels=[PanelSpec(source=y["result"], variable="tas", start=HY[0], end=HY[1], stat="std",
                          basin=y["basin"], dem=y["dem90"], name="El Yeso")],
        width_mm=120, relief="contours", contour_interval=1000, pad_km=6), [".png"])

    out["original_vs_chm_el_yeso"] = (FigureSpec(
        panels=[PanelSpec(source=y["result"], variable="tas", time="2020-07-04 12:00", basin=y["basin"],
                          dem=y["dem90"], name="Formato intermedio (WRF-SAAG nativo)"),
                PanelSpec(source=y["chm"], variable="t", time="2020-07-04 12:00", basin=y["basin"],
                          dem=y["dem90"], name="Forzante CHM (0,04° lat/lon)")],
        ncols=2, width_mm=180, relief="contours", contour_interval=1000, pad_km=6,
        title="Temperatura 2 m, 4 de julio de 2020 12:00 UTC: original frente a procesado"), [".png"])

    era5 = sorted(glob.glob("outputs/app/jobs/*_el_yeso_openmeteo-era5_*/result.nc"))
    if era5:
        out["productos_wrf_era5_el_yeso"] = (FigureSpec(
            panels=[PanelSpec(source=y["result"], variable="pr", start="2020-07-01", end="2020-07-31", stat="sum",
                              basin=y["basin"], name="WRF-SAAG"),
                    PanelSpec(source=era5[0], variable="pr", start="2020-07-01", end="2020-07-31", stat="sum",
                              basin=y["basin"], name="ERA5 (Open-Meteo)")],
            ncols=2, width_mm=180, extent_mode="union", pad_km=8, relief="none",
            title="Precipitación acumulada 1-30 de julio de 2020, El Yeso"), [".png"])

    out["tormenta_maipo_2020-07-04"] = (FigureSpec(
        panels=[PanelSpec(source=m["result"], variable="pr", start="2020-07-03 18:00", end="2020-07-05 00:00",
                          basin=m["basin"], dem=m["dem90"], name="Maipo en San Alfonso")],
        width_mm=110, dpi=110, fps=4, relief="contours", contour_interval=1000, axes="none", levels=10,
        vmin=0, vmax=10, style="outreach", lang="es",
        title="Precipitación horaria WRF-SAAG, tormenta del 4 de julio de 2020"), [".gif"])
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("data", nargs="?", default="outputs/cuencas_2020-2021", type=Path)
    ap.add_argument("out", nargs="?", default="outputs/galeria_viz", type=Path)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    for name, (spec, fmts) in figures(a.data).items():
        if a.only and name not in a.only:
            continue
        for fmt in fmts:
            t = time.time()
            rec = render_mpl.save(spec, a.out / f"{name}{fmt}")
            print(f"{name}{fmt}: {time.time() - t:.1f} s" + (f" · {rec['frames']} cuadros" if "frames" in rec else "")
                  + (f" · avisos: {rec['warnings']}" if rec.get("warnings") else ""), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
