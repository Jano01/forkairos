"""Canonical vocabulary of the forkairos intermediate format.

Every adapter maps its product to these names and units; every writer starts
from them. Short names follow the CMIP/CORDEX convention, so the files are
readable by common climate tools.

Conventions
-----------
- Units are SI (CF canonical units), except relative humidity in percent.
- Accumulated quantities (precipitation, snowfall, radiation) are stored as
  the **mean flux over the interval that ends at the time stamp**,
  ``cell_methods = "time: mean"``. A flux does not depend on the time step,
  so resampling and unit conversion cannot silently mix up per-hour and
  per-day amounts.
- ``orog`` (altitude of the source grid cell) is static and required: without
  it no elevation-based scaling is possible.
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Variable:
    name: str
    standard_name: str
    units: str
    long_name: str
    valid_range: tuple[float, float]
    cell_methods: str = "time: point"
    static: bool = False
    aliases: tuple[str, ...] = field(default_factory=tuple)

    def attrs(self) -> dict[str, str]:
        out = {
            "standard_name": self.standard_name,
            "long_name": self.long_name,
            "units": self.units,
        }
        if not self.static:
            out["cell_methods"] = self.cell_methods
        return out


_VARS = [
    Variable("tas", "air_temperature", "K",
             "Near-surface air temperature", (183.0, 333.0),
             aliases=("temperature_2m",)),
    Variable("tdps", "dew_point_temperature", "K",
             "Near-surface dew point temperature", (173.0, 323.0),
             aliases=("dewpoint_2m",)),
    Variable("hurs", "relative_humidity", "%",
             "Near-surface relative humidity, over liquid water", (0.0, 105.0),
             aliases=("relative_humidity_2m",)),
    Variable("huss", "specific_humidity", "1",
             "Near-surface specific humidity", (0.0, 0.05)),
    Variable("pr", "precipitation_flux", "kg m-2 s-1",
             "Precipitation (liquid + solid)", (0.0, 0.1), "time: mean",
             aliases=("precipitation",)),
    Variable("prsn", "snowfall_flux", "kg m-2 s-1",
             "Snowfall", (0.0, 0.1), "time: mean",
             aliases=("snowfall",)),
    Variable("rsds", "surface_downwelling_shortwave_flux_in_air", "W m-2",
             "Surface downwelling shortwave radiation", (0.0, 1500.0), "time: mean",
             aliases=("shortwave_radiation",)),
    Variable("rlds", "surface_downwelling_longwave_flux_in_air", "W m-2",
             "Surface downwelling longwave radiation", (50.0, 600.0), "time: mean",
             aliases=("longwave_radiation",)),
    Variable("uas", "eastward_wind", "m s-1",
             "Eastward near-surface wind", (-75.0, 75.0),
             aliases=("wind_u_10m",)),
    Variable("vas", "northward_wind", "m s-1",
             "Northward near-surface wind", (-75.0, 75.0),
             aliases=("wind_v_10m",)),
    Variable("sfcWind", "wind_speed", "m s-1",
             "Near-surface wind speed", (0.0, 75.0),
             aliases=("wind_speed_10m",)),
    Variable("sfcWindDir", "wind_from_direction", "degree",
             "Near-surface wind direction (from which it blows)", (0.0, 360.0),
             aliases=("wind_direction_10m",)),
    Variable("ps", "surface_air_pressure", "Pa",
             "Surface air pressure", (30000.0, 110000.0),
             aliases=("surface_pressure",)),
    Variable("clt", "cloud_area_fraction", "1",
             "Total cloud cover fraction", (0.0, 1.0),
             aliases=("cloud_cover",)),
    Variable("tas_lapse_rate", "air_temperature_lapse_rate", "K m-1",
             "Temperature lapse rate supplied by the product (positive: cooling with height)",
             (-0.05, 0.05)),
    # Pressure-level fields (extra dimension "plev", in Pa), used by TopoSCALE-type scaling
    Variable("ta", "air_temperature", "K",
             "Air temperature on pressure levels", (173.0, 333.0)),
    Variable("hur", "relative_humidity", "%",
             # Over liquid water, like hurs: the adapters convert ECMWF's mixed-phase values
             # (units.relative_humidity_mixed_to_water). Upper bound 160, not 105: ERA5 reports
             # supersaturation over ice (up to ~123 % at 500-700 hPa over the Andes in July 2020,
             # checked on the CDS file 23-dic-2026); the scaling clips the derived hurs to 100.
             "Relative humidity on pressure levels, over liquid water", (0.0, 160.0)),
    Variable("zg", "geopotential_height", "m",
             "Geopotential height of pressure levels", (-1000.0, 20000.0)),
    Variable("orog", "surface_altitude", "m",
             "Altitude of the source grid cell", (-500.0, 9000.0),
             static=True),
]

VARIABLES: dict[str, Variable] = {v.name: v for v in _VARS}

# Fields that carry a "plev" dimension (pressure in Pa) besides time and space.
PRESSURE_LEVEL = ("ta", "hur", "zg")

# Variables that a snow model forcing needs at minimum (FSM2/MuSA, CHM).
SNOW_MODEL_CORE = ("tas", "hurs", "pr", "rsds", "rlds", "sfcWind", "ps")


def get(name: str) -> Variable:
    """Return the canonical variable, accepting legacy v0.1 names as aliases."""
    if name in VARIABLES:
        return VARIABLES[name]
    for v in _VARS:
        if name in v.aliases:
            return v
    raise KeyError(f"Unknown variable {name!r}. Canonical names: {sorted(VARIABLES)}")


def canonical_name(name: str) -> str:
    return get(name).name
