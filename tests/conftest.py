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
