"""El Yeso headwaters (SPTC D-011): HRES-MBCn -> 200 m grid -> MuSA/FSM2 forcing, plus CHM 1.5.

Usage:
    python examples/yeso_cabecera.py HRES.nc DEM_32719.tif OUT_DIR --start 2020-07-01 --end 2020-07-31

Writes:
    OUT_DIR/intermediate_native.nc(.json)   product on its own grid (intermediate format)
    OUT_DIR/chm/forcing_chm.nc(.json)       CHM 1.5 CF, native grid (CHM scales by itself)
    OUT_DIR/musa/Forcing/*.nc + Forcing.json  MuSA forcing on the 200 m grid
    OUT_DIR/musa/DEM/DEM.nc                 MuSA DEM (same grid)

The product has no longwave: it is parameterized (Crawford and Duchon) only
because this script asks for it (decision SPTC M2a-2 still open).
"""
import argparse
from pathlib import Path

from forkairos import Domain
from forkairos.adapters import local
from forkairos.io import write_intermediate
from forkairos.scaling import ScalingOptions, Target, downscale
from forkairos.writers import chm, musa

BOX = (410000, 6281000, 420000, 6291000)   # EPSG:32719, SPTC D-011


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("hres")
    ap.add_argument("dem")
    ap.add_argument("out")
    ap.add_argument("--start", default="2020-07-01")
    ap.add_argument("--end", default="2020-07-31")
    ap.add_argument("--resolution", type=float, default=200.0)
    a = ap.parse_args()
    out = Path(a.out)

    domain = Domain.from_bbox(BOX, crs="EPSG:32719", name="yeso_cabecera_D011")
    f = local.fetch(a.hres, "hres_mbcn_courard", domain, a.start, a.end)
    write_intermediate(f.ds, out / "intermediate_native.nc", f.provenance)

    f_chm = local.fetch(a.hres, "hres_mbcn_courard", domain, a.start, a.end)
    chm.write(f_chm.ds, out / "chm" / "forcing_chm.nc", f_chm.provenance)

    target = Target.from_dem(a.dem, BOX, a.resolution)
    ds, prov = downscale(f.ds, target, ScalingOptions(model="fsm2", rlds_parameterization="crawford_duchon"),
                         provenance=f.provenance)
    files = musa.write(ds, out / "musa" / "Forcing", prov, prefix="yeso", freq="D",
                       dem_path=out / "musa" / "DEM" / "DEM.nc")
    print(f"MuSA: {len(files)} files; set date_ini/date_end as in {out / 'musa' / 'Forcing.json'}")


if __name__ == "__main__":
    main()
