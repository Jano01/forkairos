# Changelog

## Spatial exploration and scientific figures — 2027-01-02 (branch `v0.3`, not tagged)

Optional, read-only module `forkairos.viz` (extra `viz`: matplotlib; also in `app`). The
acquisition and preparation code is unchanged.

### Added

- `viz.source`: lazy opening of intermediate, CHM, MuSA and CR2MET files; per variable its nature
  (state, interval mean, flux, amount, direction), display units and time convention.
- `viz.stats`: an instant or a statistic over `[start, end)` read by blocks; totals only for
  precipitation-like variables, a circular mean for directions; a cell with a gap gets no value and
  is counted.
- `viz.scene`, `viz.terrain`: the exact corners of the product cells in the map CRS, basin and domain
  outlines, relief (hypsometry, hillshade, contours), extents per basin, common scale or common
  extent, colour scales and comparability checks.
- `viz.render_mpl` (PNG, SVG, PDF, GIF with metadata) and `viz.render_plotly` (app viewer, each panel
  in its file's native CRS, where the cells are exact rectangles).
- `viz.spec`: figures as JSON with a record of inputs (`forkairos_write_id`), limits, font and library
  versions; `forkairos figure <spec.json>` draws them again.
- App tab *Exploración espacial*: 1-6 panels, animation with its own frame limit, export, loading a
  saved spec.
- `examples/galeria_viz.py`: figures from the nine WRF-SAAG domains of 2020-2021.

### Verified

- The nine domains of the 2020-2021 hydrological year copied from NLHPC (2.0 GB; the 18 files match
  their provenance checksums); Copernicus GLO-90 for the nine and GLO-30 for El Yeso (43 MB).
- Geometry: native cells exact in both renderers; transformed Lambert sides within 1 m of the true
  edge; totals equal to the app's series; identical PNG when drawn again from the spec.

## Humidity consolidation; June 2020 domains prepared — 2026-12-30 (branch `v0.3`, not tagged)

Decisions of the user, 30-dic-2026: `error` stays the default of both humidity policies; for the
user's WRF-SAAG forcings, negative `Q2` `interpolate` (at most 3 h), supersaturation `preserve`,
`rh` over liquid water; `rh_basis="meteoio"` experimental.

### Changed

- WRF-SAAG results no longer carry `tdps` (CHM does not use it; there is no dew point where `Q2`
  is 0). Positive `Q2` is never changed however small; 0 is kept.
- `units.dewpoint_from_relative_humidity` returns NaN where `rh` <= 0 instead of the value at
  0.001 %.
- The app labels `rh_basis="meteoio"` as experimental.
- `examples/slurm_wrf_saag.sh`: requeues itself before the time limit, checks the cache (MD5
  manifest), prepares each basin with an explicit humidity treatment, writes its CHM forcing, and
  goes on when one basin fails.

### Fixed

- The CHM export with `undefined_direction="persist"` (and the cloud fraction of the scaling)
  needed bottleneck through xarray's `ffill`, which forkairos does not require; it failed on NLHPC.
  `units.fill_forward_backward` does the same in numpy.

### Verified

- The nine June 2020 domains (8 CAMELS-CL basins and the El Yeso mesh), from the NLHPC cache with
  no traffic: all prepared and exported to CHM, 720 hours, no NaN in the forcings; 0-6 negative
  `Q2` interpolated per domain (`verification/results/wrf_domains_2020-06.json`).
- CHM 1.5.4, case W, `clip` against `preserve`: the face `rh` never exceeds 100 %; domain SWE
  134.81 and 134.79 mm, sublimation -52.47 and -52.45 mm (`verification/results/chm_humidity_preserve.json`).

### Documentation

- `docs/desarrollo/CHM_humedad_convenciones.md`: the saturation bases of CHM's modules, for the CHM
  team. Guide and manual: decisions by origin (product, data-quality treatment, consumer model),
  NLHPC examples from the app, Python and the command line.

## Negative humidity policies; `rh` basis for CHM — 2026-12-30 (branch `v0.3`, not tagged)

### Added

- Negative-humidity policies for WRF-SAAG's `Q2` (`forkairos.humidity.treat_negative`), separate
  from the supersaturation policy: `"error"` (default), `"clip_zero"`, `"interpolate"` (linear in
  time, runs of at most `max_gap_h` hours, 3 by default, with valid values on both sides; refuses
  otherwise). Applied before `huss`/`hurs`/`tdps` are derived; the cache keeps the product's
  values; history `humidity_negative` and `config.negative_humidity` in the provenance. In
  `wrf_saag.fetch`, `app.core.new_job`, the command line (`--negative-humidity`, `--max-gap-h`) and
  the app.
- `chm.write(rh_basis="meteoio")` / `core.export_chm(rh_basis=)` and the app: an optional `rh`
  that gives CHM's MeteoIO saturation (over ice below 0 °C) the product's vapour pressure.
  Default `"water"`, unchanged. `chm.meteoio_saturation`.
- `verification/q2_negative_compare.py`.

### Verified

- The negative `Q2` is in the original WRF-SAAG files (two complete files read with netCDF4,
  bit-identical to the cache). MeteoIO 2.8.0 (the library of CHM 1.5.4 on NLHPC), called directly,
  saturates over ice below 273.16 K.

### Found in use

- WRF-SAAG has near-zero `Q2` (188 values at or below 1e-7 kg/kg in June 2020); 12 give a dew
  point below 173 K, which the validation refuses: with any negative-humidity policy the four
  Andean domains of June 2020 are still refused. Not treated: the user's decision.
- CHM 1.5.4 mixes saturation bases (MeteoIO over ice in `rh_from_obs` and `Sicart_ilwr`, over
  water in FSM and PBSM3D): no `rh` basis is right for every module.

## Humidity policy `preserve`; June 2020 archive — 2026-12-30 (branch `v0.3`, not tagged)

### Added

- Humidity policy `"preserve"` (`forkairos.humidity`), with `"error"` and `"clip"`, in the API,
  the command line (`--humidity preserve`) and the app: `hurs` above 100 % stays as the product
  gives it in the intermediate file and in the forcing; `tdps` and `huss` are not recomputed;
  the consistency of the humidity variables is checked and recorded with the supersaturation;
  a validation warning and a `SupersaturationWarning`.
- `verification/wrf_archive_check.py`: integrity (every hour, every raw field, finite values,
  accumulations, MD5 manifest) and coverage of each basin of a WRF-SAAG archive.

### Verified

- WRF-SAAG June 2020 for the 8 basins and the El Yeso mesh on NLHPC, one download of their
  window: 722 files, 12.25 GB in 41 min (5.0 MB/s, 8 requests), 53 failed attempts retried, the
  archive complete and readable; 5 basins prepared from the cache with no traffic
  (`verification/results/wrf_archive_2020-06.json`).

### Found in use

- **WRF-SAAG `Q2` is negative in places** (June 2020: 55 values in 27 hours and 32 cells of the
  window, down to -0.00137 kg/kg): the validation refuses `huss`, `hurs` and `tdps` there, under
  every humidity policy. Juncal, Maipo en San Alfonso, Olivares and the El Yeso mesh could not
  be prepared for June 2020. Not treated: the user's decision.
- CHM 1.5.4 limits the relative humidity of each mesh face to 10-100 % after interpolating the
  vapour pressure (`rh_from_obs`, `kunkel_rh`, `rh_no_lapse`), and its MeteoIO saturation is over
  ice below 0 °C, while forkairos writes `rh` over liquid water (user guide, "Cómo usa CHM 1.5.4
  la humedad del forzante").

## Large downloads — 2026-12-30 (branch `v0.3`, not tagged)

### Verified

- NLHPC, one day of the window of 8 basins and El Yeso (26 files): 289, 150 and 77 s with 2, 4
  and 8 simultaneous requests (first version: 245, 406, 207 s); 416-423 MB per day instead of
  750; files identical between runs and with a cache of the earlier version; no lock left after
  a SIGTERM; nearby basins cut from the cache with no traffic
  (`verification/results/bench_wrf_download.json`).

### Added

- `forkairos` command: `fetch PROVIDER` (the app's job, without the app), `resume JOB`,
  `prefetch-wrf` (one download for the window of several basins, `--dry-run` to estimate).
- `workers` (simultaneous requests) in `wrf_saag.fetch`, `prefetch`, `HttpSource`,
  `app.core.new_job` and the app (4 by default, at most 10: the NCAR GDEX limit per user).
- Shared cache folder: `--cache-dir`, `$FORKAIROS_CACHE`, *Carpeta de caché* in the app. Two
  processes on one cache do not download the same file twice; a file in a cached larger window
  is cut from it (`cut_from` attribute).
- Download statistics in the provenance: files, cached, cut, MB, MB/s, requests, failed attempts.
- `examples/slurm_wrf_saag.sh`; `verification/bench_wrf_download.py` and its Slurm job.

### Changed

- WRF-SAAG over HTTPS: the HDF5 structure is read in separate processes and in 64 KB blocks
  (h5py serializes calls in a process; 1 MB blocks were half the traffic). The `saag` extra
  needs `h5py` and `requests` only (`fsspec` and `aiohttp` are no longer used).
- A file is locked only while it is downloaded; the app's job ends cleanly on SIGTERM.

### Fixed

- Up to 24 requests could be in flight to NCAR GDEX (2 files × 12 ranges), over its limit of 10.

## WRF-SAAG for CHM, operational — 2026-12-29 (branch `v0.3`, not tagged)

### Verified

- CHM 1.5.4 on NLHPC with WRF-SAAG prepared through the app path only (17-19 Jun 2020, El Yeso):
  clean runs; the forcing agrees with the raw WRF-SAAG files; the mass balance closes; the large
  one-hour SWE increases are avalanche deposits of CHM's `snow_slide`, not a forcing error
  (`verification/results/chm_acceptance_wrf*.json`).

### Added

- **Humidity policy** (`forkairos.humidity`), in the API and the app. `"error"` (default) refuses
  `hurs` above 105 %, as before. `"clip"` keeps the product's values in the intermediate file
  (a validation warning instead of an error) and limits `hurs` to 100 % when a CHM forcing is
  prepared; `tdps` and `huss` are recomputed at those values, `tas` and `ps` are not touched,
  and the history (`humidity_clip`) and the provenance record every change. Parameters:
  `schema.validate(humidity=)`, `io.write_intermediate(humidity=)`, `chm.write(humidity=)`,
  `app.core.new_job(humidity=)`, `app.core.export_chm(humidity=, undefined_direction=)`.
- App: the humidity policy in the download form and the CHM export (preset to the download's
  policy, with the count of values above 100 %), and the choice for undefined wind directions.
- `verification/wrf_forcing_checks.py`, `verification/chm/balance_ugrid.py`, and
  `armar_json_fk.py --outputs` for diagnostic CHM runs.

### Fixed

- `regrid_projected` refused a projected source with an undefined wind direction (a calm), although
  the direction is recomputed from the regridded `uas`/`vas`. Found exporting WRF-SAAG to CHM.

### Changed

- `verification/chm_acceptance_wrf.py` now uses only the app's path (job + `export_chm`); the
  test-only `--clip-hurs-for-test` is gone.

## Acceptance — 2026-12-29 (still 0.2.0rc1, not tagged)

### Verified

- **CHM 1.5.4 on NLHPC**, authorised by the user, in a directory of its own, with nothing written in
  SnowDA7.
  - The forkairos forcing is equivalent, for CHM, to the CF file SnowDA7 ran with: 1104 stamps,
    largest difference 2.8e-14 (`results/chm_equivalence_direct.json`).
  - The same run as SnowDA7's version test A, with only the forcing changed, gives identical
    output: 0 differences in `swe` and `snowdepthavg_vert`, with byte-identical point files
    (`results/chm_acceptance_A.json`).
  - Tools: `verification/chm/armar_json_fk.py`, `aceptacion.sh`, `compare_ugrid.py`.
- **CDS:** the day's values equal ARCO, at most 0.001 K and 0.0003 mm/h apart
  (`verification/providers_cds_values.py`). The altitude request stayed queued more than two hours.
  This is recorded as a limitation of the service, and the case is closed without it.

### Added

- `docs/guia_usuario/guia_usuario.pdf`: a practical user guide, separate from the technical
  manual. It covers installing, downloading data and preparing CHM and MuSA forcings, with the
  limitations of each version.

## After the independent review — 2026-12-29 (still 0.2.0rc1, not tagged)

### Changed (may change results)

- **`ScalingOptions.rlds_method` defaults to `"interpolation"`** (was `"auto"`). The product
  longwave is now interpolated, with no physical transformation, unless a correction is asked for.
  - With relief, the v0.2.0rc1 defaults applied the altitude correction (`elevation_emissivity`).
    Results made with the defaults now differ for `rlds`; `rlds_method="auto"` gives the earlier
    behaviour.
  - `"auto"` and `"sky_view"` are unchanged and still available. The equations of
    `elevation_emissivity` did not change.
  - The provenance records the option (`scaling_options`) and the method of each variable, so files
    already written can be told apart.
  - The app's MuSA export and `app.core.export_musa` follow the new default; the app lists
    "Sin corrección (interpolación)" first.
  - `verification/integration_offline.py` now asks for `"auto"` explicitly, so its recorded results
    still apply.

### Fixed

- **Provenance integrity.** A data file and its JSON record are two renames, not one transaction.
  - Each write now has an id (`forkairos_write_id`). It goes in the NetCDF before its rename, and in
    the record with the MD5 and SHA-256. The record itself is written atomically.
  - `provenance.check` / `require` compare the two. `io.open_intermediate`, the app's exports and
    `musa.check` refuse a mismatch with `ProvenanceMismatch`. The app's statistics tab only warns.
  - A MuSA folder's record lists every file and the DEM.
  - Tests: `tests/test_provenance_integrity.py`. They cover an interruption between the two renames,
    an overwrite of one side, and a stray, missing or foreign file.

### Added

- `verification/chm_compare.py`: automatic equivalence, for CHM 1.5.4, of two CF forcings. It checks
  what CHM reads according to its source, with justified tolerances.
  `chm_forcing_equivalence.py --reference` uses it. **The comparison with the file CHM 1.5.4 ran with
  is not done**: that file is on the cluster.
- Live checks: ARCO, one day, identical to the cache. Open-Meteo `era5` precipitation over a rain
  event: the preceding hour [C]. CDS: one day, its altitude request still queued.
  `verification/acquisition_audit.py` checks offline what each provider returned:
  - requested against received;
  - coverage, units and accumulations;
  - missing values;
  - cache reuse;
  - provenance and the intermediate round trip.

### Documentation

- README: the supported products plus adapters, instead of "any product". The three stages are
  acquisition, preparation and optional transformation. The table separates what is demonstrated,
  preliminary and pending.
- VALIDACION, the manual (chapter 13) and `verification/README.md` are updated to this state.

## Consolidation after the v0.2.0rc1 tag — 2026-12-29 (still 0.2.0rc1)

The scope is now defined: forkairos acquires, prepares and delivers forcings. Its parts come in
three levels:
- the core;
- model integration and optional published methods;
- experimental options, off by default.

The inventory is in `docs/desarrollo/AUDITORIA.md`.

### Changed

- **Longwave altitude correction can be switched off.** `ScalingOptions.rlds_method`:
  - `"auto"` (default), as before;
  - `"sky_view"`: no altitude correction;
  - `"interpolation"`: no correction.

  The provenance records the fraction of negative cloud terms carried to the target. `downscale`
  notes when its output would not pass validation. The Río Toro case is a test
  (`tests/test_longwave_limitation.py`).
- **App MuSA export** scales chunk by chunk (`downscale_to_file`, `chunk_days`), with the same
  files. It offers the longwave choice.
- **Provider conventions checked against real data.**
  - Open-Meteo `era5`: `hurs` is over liquid water [C], and its radiation is the mean of the
    preceding hour [C].
  - The precipitation timing stays [H]: the check had no rain.
  - `surface_pressure` is not the model's (2.5–3.5 hPa below ERA5), and this is noted in the
    provenance.
  - ECMWF Open Data level humidity is GRIB paramId 157 [C]; the mixed phase is [H].
- **Atomic writes** for the intermediate files, the CHM and MuSA forcings, the DEM and the
  Open-Meteo cache. An interruption leaves no truncated file, and a truncated cache entry is
  downloaded again.

### Added

- `verification/`: the scripts, environments and summarised results of the checks on real data:
  - offline integration;
  - longwave origin;
  - Open-Meteo and ECMWF Open Data conventions;
  - cfchecker;
  - MuSA open loop in WSL;
  - CHM forcing equivalence.

  It also has the CHM 1.5.4 integration procedure (`verification/chm/PROCEDURE.md`; CHM 1.4.5 is
  no longer on the cluster).
- `docs/desarrollo/`: an audit, a guide for human development, and the validation state with the
  acceptance criteria.

### Checked

- 259 tests pass offline.
- The CHM writer, applied to the original HRES-MBCn forcing, gives value by value the CF forcing
  CHM 1.5.4 ran with in `chm-da`. Only the `Qsi` unit label differs.

### Pending for 0.2.0

- A CHM run with a forkairos file (NLHPC, when authorised).
- The longwave decision is no longer a requirement: the method is optional, can be switched off,
  and never writes invalid results.

## 0.2.0rc1 — 2026-12-29 (branch `v2`)

Release candidate after the v0.2 stabilization. The stable 0.2.0 still needs a CHM run with a
forkairos forcing and a decision on the longwave issue below (see *Pending*). Details, checks and
acceptance criteria: chapter 13 of the manual (`docs/manual/forkairos_manual.pdf`, Spanish).

### Changed — results differ from earlier v0.2 development builds

- **Intermediate format 2.** `hur` is over liquid water; a date range means whole days of
  end-labelled intervals, stated in `time_coverage_start`/`_end`/`_resolution`. Format-1 files
  are refused (`IncompatibleFormat`); `io.migrate_v1` converts one only when its provenance
  identifies the original conventions (never scaled files), otherwise regenerate it. (F03)
- **Mass-conserving bilinear precipitation** (`precipitation_remap="bilinear_conserving"`) now
  conserves the mass per source-cell contribution and in total at every step; it was off when a
  cell fell back to the conservative method. It does not reconstruct each source cell's mean on
  the final raster. (F01)
- **Wind.** Mean scalar speed and mean vector are kept apart; components are no longer rescaled to
  the speed. A null or near-null mean vector gives an undefined direction (NaN). The CHM writer
  takes `undefined_direction="error" | "persist" | degrees`. (F04)
- **Coverage.** Nearest cell only between the outer cell centres and the cell edges; a target
  beyond the product cells, or a NaN inside the domain, is an error. The DEM must cover the
  target. (F06)
- **Extrapolation beyond the pressure levels**: `max_extrapolation_m` (500 m),
  `extrapolation_policy` (`error`, `warn`, `fallback`), `max_extrapolated_fraction` (10 %).
  Operational, configurable values, not physically validated thresholds. (F05)
- **Longwave sky view correction** follows the terrain rule of the shortwave, not the altitude
  rule. (F08)
- **Open-Meteo pressure-level humidity** is no longer converted as if it were the IFS's, and is not
  used for scaling (convention not verified). (F09)
- **DEM**: a tile absent at the provider (HTTP 404) is an error unless `missing_tiles="sea"`
  confirms it is ocean (app: a checkbox). (F10)
- A regular but incomplete period no longer passes validation. (F02)

### Added

- Per-variable processing history (`forkairos_history`); repeating an elevation or terrain
  correction is refused unless `allow_repeated_corrections=True`; external bias correction (e.g.
  MBCn) is declared in the local specification and does not block elevation scaling. (F07)
- Provider conventions table (`adapters.base.CONVENTIONS`) in every provenance record. (F09)
- CF metadata on writing: `time_bnds`, `lat_bnds`/`lon_bnds`, a `crs` grid mapping for projected
  grids, `height_2m`/`height_10m`, a comment on terrain-corrected radiation. Removed on reading,
  so the in-memory format is unchanged. Checked with cfchecker 4.1.0 (CF-1.8): no errors, no
  warnings. (F11)
- `scaling.downscale_to_file` and `io.IncrementalWriter`: the scaled output written chunk by chunk,
  the same file as `downscale` + `write_intermediate`, no partial file on failure. (F12)

### Checked

- 246 tests pass offline.
- Offline end-to-end runs on cached real data: El Yeso (ERA5 ARCO with levels; HRES-MBCn) and
  Río Toro (ERA5 ARCO, 6 months, NASADEM, app MuSA export); reproducible from the cache.
- A short MuSA/FSM2 open-loop run (no assimilation) on a forkairos forcing, in an isolated WSL
  environment.

### Known limitations

- Longwave (`elevation_emissivity`) at very dry, high cells: in Río Toro (September 2026), 11 of
  12.5 million values fell below 50 W m-2, where the product's cloud part of the emissivity is
  negative and the level humidity is almost zero. Validation stops there; the method change is
  pending a decision.
- The app's MuSA export still scales in memory.
- Figures in the README and the manual, and outputs written before 2026-12-29, predate the
  stabilization.

### Pending for 0.2.0

- A CHM run with a forkairos forcing (cluster, deferred).
- The longwave decision above, then September in Río Toro again.
