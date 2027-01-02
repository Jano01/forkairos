# forkairos

**Meteorological forcings from the supported products, in one CF format, scaled to the terrain only when
needed and asked for. Other products are added through adapters.**

> **Status: v0.2.0rc1, release candidate (branch `v2`).** forkairos acquires, prepares and delivers
> forcings; it is not a new downscaling method. Its parts come in three levels:
> - a **core**: adapters for local NetCDF, ERA5 (Google's ARCO copy or the CDS), ECMWF HRES
>   (Open Data) and Open-Meteo; format 2, checks, provenance and atomic writes;
> - **model integration** with optional published methods: TopoSCALE-style scaling and writers for
>   MuSA/FSM2 and CHM 1.5;
> - **experimental options**, off by default.
>
> Three stages, kept apart:
> 1. **acquisition**: an adapter downloads or reads a product;
> 2. **preparation**: conversion to the intermediate format, with checks and provenance;
> 3. **optional physical transformation**: scaling to the terrain, per variable, recorded with its reason.
>
> What the verifications ([`verification/`](verification/)) show, on real data:
>
> | State | What |
> |---|---|
> | Demonstrated | Offline integration end to end. Format 2 and its CF metadata pass `cfchecker`. Writes are atomic, and a data file with a record that is not its own is refused. ARCO, Open-Meteo (`era5`), ECMWF Open Data and DEM downloads were checked on short real periods. CHM 1.5.4 on NLHPC: the forkairos forcing is equivalent to the CF file CHM already ran with, and a run with it gives output identical to the reference run. |
> | Preliminary | MuSA/FSM2: a short open-loop run read a forkairos forcing, without assimilation. CDS: one day, its values equal to ARCO; the altitude request stayed in the CDS queue (see `verification/README.md`). Open-Meteo models other than `era5`: their conventions are hypotheses [H]. |
>
> The longwave altitude correction is optional and off by default (`rlds_method="interpolation"`
> since the review of 29-dic-2026; this can change results, see the CHANGELOG).
>
> Where to read more:
> - what changed: [`CHANGELOG.md`](CHANGELOG.md), and chapter 13 of the manual
>   ([`docs/manual/forkairos_manual.pdf`](docs/manual/forkairos_manual.pdf), Spanish);
> - the module audit, a guide for human development and the validation state:
>   [`docs/desarrollo/`](docs/desarrollo/) (Spanish);
> - a practical user guide (install, download, prepare forcings), separate from the manual:
>   [`docs/guia_usuario/guia_usuario.pdf`](docs/guia_usuario/guia_usuario.pdf) (Spanish);
> - the checks on real data, reproducible: [`verification/`](verification/). A desktop app (`forkairos-app`) shows the basin, launches downloads and plots the series.
> v0.1 lives on `main`.
> Design and evaluation of v0.1: [`docs/EVALUACION_v2.md`](docs/EVALUACION_v2.md) (Spanish).

```
product ──adapter──▶ intermediate format ──scaling (if needed and possible)──▶ writer ──▶ model forcing
(ERA5 ARCO/CDS,      CF, SI, hourly,       optional, per variable,             CF, CHM,    + provenance .json
 ECMWF Open Data,    native grid, with     recorded with its reason            FSM2/MuSA
 Open-Meteo, local   source cell altitude
 NetCDF + YAML spec)
```

## Why

Snow and hydrological models need the same handful of variables (temperature, humidity,
precipitation, shortwave and longwave radiation, wind, pressure), but every product names,
accumulates and labels them differently, and terrain corrections are easy to apply twice or
not at all. forkairos:

1. brings each supported product to **one intermediate format** with explicit units and CF metadata
   (a local NetCDF needs a YAML specification of its variables and true units; a new product needs
   an adapter);
2. **checks** it (structure, units, physical ranges, NaN) and reports every problem at once;
3. scales to the target grid or points **only where it is needed and possible**
   (e.g. not when the target model, such as CHM, already applies its own lapse rates), and
   says why for each variable;
4. writes a **provenance record** next to every output: product, checksums, version,
   configuration and scaling decisions.

## Examples

Real outputs for the El Yeso basin (central Andes of Chile), made with
[`docs/img/make_figures.py`](docs/img/make_figures.py) before the v0.2 stabilization (29-dic-2026):
they show how forkairos works, not current results.

**What a download brings.** ERA5 cells over the basin and its 5 km margin, each with the
altitude of the model (`orog`, required in the intermediate format): more than 2,500 m below the
peaks, which is why scaling to the terrain matters.

![ERA5 cells and their altitude over the El Yeso basin](docs/img/domain_cells.png)

**One format for every product.** A month of hourly ERA5 in the intermediate format, read back
in reading units.

![Daily temperature, precipitation and shortwave radiation, ERA5, July 2020](docs/img/series_era5.png)

**Scaled to the terrain, only where needed.** The same month on a 200 m grid from the
Copernicus GLO-30 DEM: temperature from the pressure levels (TopoSCALE), shortwave with slope,
aspect and horizon shading. Unscaled, ERA5 gives one value for the whole box.

![Terrain, temperature and shortwave at 200 m](docs/img/scaled_200m.png)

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
| `ta`, `hur`, `zg` | Temperature, relative humidity and geopotential height on pressure levels (`plev`, Pa; optional) | K, %, m |

Relative humidity is over liquid water. Each file carries its period (`time_coverage_*`), the
humidity basis, and per variable its processing history (`forkairos_history`: native, bias
corrected by the provider, interpolated, scaled by elevation, terrain-corrected...). Written files
add CF bounds, a grid mapping and reference heights (checked with cfchecker 4.1, CF-1.8); files of
the earlier format are refused (`forkairos.io.migrate_v1` converts them only when provable).

```python
from forkairos import Domain, validate

domain = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
report = validate(ds, require=("tas", "hurs", "pr", "rsds", "rlds", "sfcWind", "ps"))
print(report)          # every error and warning, not just the first
report.raise_if_errors()
```

## Adapters and scaling

```python
from forkairos import Domain
from forkairos.adapters import local, era5, era5_arco, ecmwf_open, open_meteo
from forkairos.scaling import Target, ScalingOptions, plan, downscale
from forkairos.io import write_intermediate

domain = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
fetched = local.fetch("forz_ECMWF_ElYeso.nc", "hres_mbcn_courard", domain, "2020-07-01", "2020-07-31")
# or: fetched = era5_arco.fetch(domain, "2020-07-01", "2020-07-31")   # no account, no queue
#     (Google's public ARCO-ERA5: downloads each global hour and cuts it, ~10 min a month)
# or: fetched = era5.fetch(domain, "2020-07-01", "2020-07-31")   # needs ~/.cdsapirc
#     (one CDS request per month with all variables: the CDS queues each for hours
#      and rejects several queued at once, so they go one after another)
# or: fetched = ecmwf_open.fetch(domain, "2026-11-01", "2026-11-30", resolution="0p1")
#     (official HRES forecast, CC BY 4.0, no account: 00/12 UTC runs stitched, 3-hourly;
#      0.25 degree from 2024-03-06, 0.1 degree from 2026-10-21; needs eccodes)
# or: fetched = open_meteo.fetch(domain, "2020-07-01", "2020-07-31", model="era5")
#     (no credentials; non-commercial use; Open-Meteo's own downscaling disabled)

target = Target.from_dem("dem_32719.tif", bounds=(410000, 6281000, 420000, 6291000), resolution=200)
# or download the DEM (public, no account): cop30, cop90, nasadem or alos
#     from forkairos import dem
#     target = dem.fetch(domain, "cop30").target(resolution=200)
decisions, diagnostics = plan(fetched.ds, target)       # what would be done, and why
ds, prov = downscale(fetched.ds, target,
                     ScalingOptions(rlds_parameterization="crawford_duchon"),  # product has no longwave
                     provenance=fetched.provenance)
write_intermediate(ds, "forcing_200m.nc", prov)         # + forcing_200m.nc.json
# large grids or long periods: scale and write chunk by chunk (same file, bounded memory)
#     from forkairos.scaling import downscale_to_file
#     downscale_to_file(fetched.ds, target, "forcing_200m.nc", ScalingOptions(...))
```

DEMs for the target (`forkairos.dem`), read only over the domain from public Cloud-Optimized
GeoTIFFs: Copernicus GLO-30 and GLO-90 (AWS; surface model, EGM2008), NASADEM (SRTM, EGM96)
and ALOS AW3D30 (surface model, EGM96), the last two from Microsoft Planetary Computer with an
anonymous token. The output is a GeoTIFF in the domain's UTM zone, with a margin for the horizon
computation and a provenance record citing the product's DOI.

Model writers. MuSA/FSM2 read the MuSA files in a short run. The CHM file follows what CHM 1.5.4
reads according to its source; CHM 1.5.4 ran with one and gave output identical to the reference run:

```python
from forkairos.writers import chm, musa

musa.write(ds, "DATA/Forcing", prov, freq="D", dem_path="DATA/DEM/DEM.nc")  # MuSA/FSM2, scaled grid
chm.write(fetched.ds, "forcing_chm.nc", fetched.provenance)                 # CHM 1.5, native grid
```

A full example for the El Yeso headwaters is in [`examples/yeso_cabecera.py`](examples/yeso_cabecera.py).

The target must lie within the product cells (nearest cell only between the outer cell centres
and their edges; beyond, an error), and a missing value inside the domain is an error, never
filled. Wind speed (mean scalar) and wind components (mean vector) are interpolated apart; a calm
has no direction (NaN), and the CHM writer asks how to handle it (`undefined_direction`).

Per variable, scaling runs only if it is **needed** (the target model does not scale by itself;
the product is coarser than the target; the target differs in altitude; the variable depends on
terrain) and **possible** (the inputs exist). Precipitation has no altitude gradient and wind is
only interpolated unless explicitly configured. The product longwave is only interpolated unless
`rlds_method="auto"` or `"sky_view"` is asked for.

With pressure levels (`era5.fetch(..., pressure_levels=[700, 600, 500])`, or an Open-Meteo
forecast model), temperature and humidity are interpolated in height between the levels around
each target cell (TopoSCALE, Fiddes and Gruber 2014,
[doi:10.5194/gmd-7-387-2014](https://doi.org/10.5194/gmd-7-387-2014)). This gives free-atmosphere
values: no surface inversions or boundary layer. Beyond `max_extrapolation_m` (500 m) from the
levels, `extrapolation_policy` decides: `"fallback"` (default: lapse rate and constant specific
humidity there), `"warn"` or `"error"`.

Precipitation is interpolated bilinearly by default (smooth). The mass ratio between target and
source (from exact cell overlaps) is recorded in the provenance. Mass-conserving alternatives:
`ScalingOptions(precipitation_remap="conservative")` (area-weighted, piecewise constant) or
`"bilinear_conserving"` (bilinear, with each source cell's contribution rescaled to keep its mass;
the total is conserved at every step). Known limitations are listed in the manual and in
[`CHANGELOG.md`](CHANGELOG.md).

## App

```bash
pip install -e ".[app]"
forkairos-app            # opens http://localhost:8501
forkairos-window         # the same app in its own window (Chrome or Edge in app mode)
```

`forkairos-window` starts the app in the background if it is not running, so a desktop shortcut
to it (`pythonw path/to/src/forkairos/app/window.py --dir WORK_FOLDER` also works without
installing) opens forkairos like a program; downloads go on after the window is closed.


Load a basin (GeoPackage, GeoJSON, KML or zipped shapefile), choose the provider and the period,
and see on the map the product cells the download will bring. Each download runs in its own
process and leaves its files in `outputs/app/jobs/`, so a CDS request that waits hours in the
queue does not block the app. Results show on the map (cells coloured by model altitude or by any
variable) and as hourly, daily or monthly series, weighted by the basin area in each cell.
The analysis tab exports the loaded result as a CHM 1.5 forcing (native grid), with the
temperature lapse rate CHM's `Dist_tlapse` needs: constant, from the product, or from the pressure
levels above each cell surface. It can also resample to the CR2MET grid (0.05°) or another regular grid
(`forkairos.regrid`: precipitation conservative, the rest bilinear; no detail is added).
A DEM tile the provider does not publish stops the download unless you confirm it is sea.
A download can also bring a DEM of the basin (`forkairos.dem`: Copernicus GLO-30/90, NASADEM or
ALOS AW3D30), first and in seconds, or only the DEM; it is saved in the job folder and can be
downloaded from the app. The interface is in Spanish.

## Maps and scientific figures (v0.3, optional)

`pip install "forkairos[viz]"` adds `forkairos.viz` and the app tab *Exploración espacial*: maps of
any forkairos file (intermediate format, CHM or MuSA forcing, CR2MET) on the product's own cells
(WRF-SAAG in its Lambert), an instant or a statistic the variable admits (totals only for
precipitation, a circular mean for directions), relief from a DEM, panels that compare products,
basins, periods or the original against the processed file, animations with a fixed colour scale,
and export to PNG, SVG, PDF or GIF. A "continuous" view is a graphical interpolation, labelled as
such; it never changes the data. Every figure is saved with a `.spec.json` that draws it again:

```bash
forkairos figure pr_anual.spec.json -o pr_annual.pdf --lang en
```

Read-only: nothing here writes a NetCDF or builds a forcing. `examples/galeria_viz.py` draws the
examples from the nine WRF-SAAG domains of 2020-2021 (user guide, section "Exploración espacial").

## Without the app (scripts, Slurm, cron)

```bash
forkairos fetch wrf_saag --basin basin.gpkg --start 2020-06-17 --end 2020-06-19 \
    --work-dir WORK --cache-dir ~/forkairos_cache --workers 4 --humidity clip
forkairos resume WORK/jobs/<job>                 # after a failure, a time limit or scancel
forkairos prefetch-wrf --basin a.gpkg --basin b.gpkg --start ... --end ... --dry-run
```

`fetch` makes the same job folder as the app. The cache (`--cache-dir`, else `$FORKAIROS_CACHE`)
can be shared: nothing is downloaded twice, an interrupted download goes on where it stopped, and
for WRF-SAAG the basins inside a window already downloaded are cut from it with no traffic.
At most `--workers` requests go to NCAR GDEX at once (4 by default; its limit is 10 per user).
No MPI, Slurm or Dask is needed; `examples/slurm_wrf_saag.sh` is a Slurm example. Measured on
NLHPC: `verification/README.md`, case `bench_wrf_download`.

## Development

```bash
pip install -e ".[dev]"
pytest -m "not network"     # offline; -m network adds 4 small checks against free services
```

Checks that need real data, the network or a model (MuSA in WSL, cfchecker, CHM) are in
[`verification/`](verification/), with their environments and summarised results. A guide for
studying or reimplementing forkairos, module by module with the tests as specification, is in
[`docs/desarrollo/GUIA_DESARROLLO.md`](docs/desarrollo/GUIA_DESARROLLO.md).

## License

MIT — see [LICENSE](LICENSE).
