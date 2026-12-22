"""Product adapters: each returns the intermediate format and its provenance."""
from forkairos.adapters import era5, local, open_meteo
from forkairos.adapters.base import Fetched

__all__ = ["Fetched", "era5", "local", "open_meteo"]
