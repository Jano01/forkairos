import json
import os
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import box

from forkairos.domain import Domain
from forkairos.schema import finalize


@pytest.fixture
def synthetic_shapefile(tmp_path):
    """Synthetic rectangular basin in the central Andes."""
    gdf = gpd.GeoDataFrame(geometry=[box(-70.5, -33.8, -70.0, -33.3)], crs="EPSG:4326")
    path = tmp_path / "test_basin.gpkg"
    gdf.to_file(path)
    return path


@pytest.fixture
def synthetic_domain(synthetic_shapefile):
    return Domain(synthetic_shapefile, buffer_km=5.0)


@pytest.fixture
def intermediate():
    """Valid intermediate dataset: 3 x 4 cells, 48 hourly steps, canonical units."""
    time = pd.date_range("2020-07-01", periods=48, freq="1h")
    lat = np.array([-33.75, -33.70, -33.65])
    lon = np.array([-70.25, -70.20, -70.15, -70.10])
    rng = np.random.default_rng(0)
    shape = (48, 3, 4)
    hour = time.hour.to_numpy()[:, None, None]
    day = np.clip(np.sin((hour - 6) / 12 * np.pi), 0, None)
    ds = xr.Dataset(
        {
            "tas": (("time", "lat", "lon"), 268 + 6 * day + rng.normal(0, 1, shape)),
            "hurs": (("time", "lat", "lon"), rng.uniform(20, 95, shape)),
            "pr": (("time", "lat", "lon"), rng.exponential(2e-4, shape)),
            "rsds": (("time", "lat", "lon"), np.broadcast_to(700 * day, shape).copy()),
            "rlds": (("time", "lat", "lon"), rng.uniform(180, 320, shape)),
            "sfcWind": (("time", "lat", "lon"), rng.gamma(2, 2, shape)),
            "ps": (("time", "lat", "lon"), rng.uniform(60000, 65000, shape)),
            "orog": (("lat", "lon"), rng.uniform(2500, 4500, (3, 4))),
        },
        coords={"time": time, "lat": lat, "lon": lon},
    )
    return finalize(ds, product="synthetic")


# ----------------------------------------------------------------------------- local data
# Tests on data that is not in the repository read their location from the same file as the
# verification scripts: verification/local_data.json (ignored by git; copy it from
# verification/local_data.example.json), or the file named by FORKAIROS_LOCAL_DATA.
# A test whose data is not configured, or not on this machine, is skipped.
LOCAL_DATA = Path(os.environ.get("FORKAIROS_LOCAL_DATA",
                                 Path(__file__).resolve().parents[1] / "verification" / "local_data.json"))


def local_data_path(key: str) -> Path | None:
    """The path configured for ``key``, or None when it is not configured or not on disk."""
    if not LOCAL_DATA.exists():
        return None
    value = json.loads(LOCAL_DATA.read_text(encoding="utf-8")).get(key)
    if not value or "path/to" in value:
        return None
    p = Path(value)
    return p if p.exists() else None


@pytest.fixture
def local_data():
    """``local_data("hres")`` gives the configured path, or skips the test."""
    def get(key: str) -> Path:
        p = local_data_path(key)
        if p is None:
            pytest.skip(f"local data {key!r} not configured in {LOCAL_DATA.name} or not on this machine")
        return p
    return get
