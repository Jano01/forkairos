# forkairos

**Meteorological forcings from any product, in one CF format, scaled to the terrain only when needed.**

> **Status: v0.2 in development (branch `v2`).** The core (format, checks, provenance) works;
> adapters, scaling and writers are being rebuilt. v0.1 lives on `main`.
> Design and evaluation of v0.1: [`docs/EVALUACION_v2.md`](docs/EVALUACION_v2.md) (Spanish).

```
product ──adapter──▶ intermediate format ──scaling (if needed and possible)──▶ writer ──▶ model forcing
(ERA5, ERA5-Land,    CF, SI, hourly,       decided per variable,               CF, CHM,    + provenance .json
 Open-Meteo, any     native grid, with     recorded with its reason            FSM2/MuSA
 local NetCDF)       source cell altitude
```

## Why

Snow and hydrological models need the same handful of variables (temperature, humidity,
precipitation, shortwave and longwave radiation, wind, pressure), but every product names,
accumulates and labels them differently, and terrain corrections are easy to apply twice or
not at all. forkairos:

1. brings any product to **one intermediate format** with explicit units and CF metadata;
2. **checks** it (structure, units, physical ranges, NaN) and reports every problem at once;
3. scales to the target grid or points **only where it is needed and possible**
   (e.g. not when the target model, such as CHM, already applies its own lapse rates), and
   says why for each variable;
4. writes a **provenance record** next to every output: product, checksums, version,
   configuration and scaling decisions.

## Intermediate format

Short names follow CMIP. Accumulated quantities are stored as **mean fluxes over the interval
ending at the time stamp** (`cell_methods = "time: mean"`), so they do not depend on the time step.

| Name | Quantity | Units |
|---|---|---|
| `tas` | Air temperature | K |
| `tdps` | Dew point temperature | K |
| `hurs` | Relative humidity | % |
| `huss` | Specific humidity | 1 |
| `pr` | Precipitation (liquid + solid) | kg m-2 s-1 |
| `prsn` | Snowfall | kg m-2 s-1 |
| `rsds` | Downwelling shortwave radiation | W m-2 |
| `rlds` | Downwelling longwave radiation | W m-2 |
| `uas`, `vas` | Wind components | m s-1 |
| `sfcWind`, `sfcWindDir` | Wind speed and direction (from) | m s-1, degree |
| `ps` | Surface pressure | Pa |
| `clt` | Cloud cover fraction | 1 |
| `orog` | **Altitude of the source cell (required, static)** | m |

```python
from forkairos import Domain, validate

domain = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
report = validate(ds, require=("tas", "hurs", "pr", "rsds", "rlds", "sfcWind", "ps"))
print(report)          # every error and warning, not just the first
report.raise_if_errors()
```

## Development

```bash
pip install -e ".[dev]"
pytest
```

## License

MIT — see [LICENSE](LICENSE).
