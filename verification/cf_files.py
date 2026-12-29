"""Case cf (verification/README.md): write the files checked with cfchecker.

    python verification/cf_files.py OUT_DIR [OLD_V1_FILE]
    cfchecks OUT_DIR/*.nc            # in the isolated cfchecker environment (README)

Three synthetic intermediate files (geographic grid, projected grid, points) built from the
test fixtures, and, if given, a real format-1 file migrated to format 2.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from test_cf import _with_period  # noqa: E402
from test_scaling import source, write_dem  # noqa: E402

from forkairos import io, schema  # noqa: E402
from forkairos.provenance import Provenance  # noqa: E402
from forkairos.scaling import ScalingOptions, Target, downscale  # noqa: E402

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
ds = _with_period(source(times=24)).assign_attrs({schema.HEIGHTS_ATTR: "2 10"})
io.write_intermediate(ds, out / "geographic.nc", Provenance(product="synthetic"))
rows = np.arange(60)[:, None]
dem = write_dem(out / "plane.tif", 3000.0 + 20.0 * rows + 0 * np.arange(60)[None, :])
src = ds.assign_coords(lat=[-33.60, -33.56, -33.52], lon=[-70.10, -70.06, -70.02])
tg = Target.from_dem(str(dem), (401000, 6285000, 404000, 6288000), 200, horizon_buffer_m=800)
o, prov = downscale(src, tg, ScalingOptions(ratio_min=1.0, rlds_parameterization="crawford_duchon"))
io.write_intermediate(o, out / "projected.nc", prov)
pt, prov = downscale(src, Target.from_points([-33.57], [-70.05], [3800.0]),
                     ScalingOptions(rlds_parameterization="crawford_duchon"))
io.write_intermediate(pt, out / "points.nc", prov)
if len(sys.argv) > 2:
    old = Path(sys.argv[2])
    io.migrate_v1(old, out / (old.stem + "_v2.nc"))
