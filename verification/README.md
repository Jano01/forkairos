# Verification beyond the test suite

The unit and regression tests (`tests/`, `pytest -m "not network"`) run on synthetic data and
need nothing else. This folder holds the checks that need **real data, the network or another
model**: the scripts, how to run them, the environments they used, and small summaries of their
results. No data, cache or credential is in the repository. Each script says what it reads.

Checked on 29-dic-2026 on branch `v2` (commits up to 3ec79d5; the network checks of ARCO, the CDS
and Open-Meteo precipitation after the user authorised them, at 55a4a41), Windows 11. The Python was the
user's Anaconda base, used read only: forkairos was put on the path with `PYTHONPATH=src`, not
installed. Each case below is marked:

- **[C]** run, with its result kept in `results/`;
- **[R]** run, with only the figures that appear here, copied from the console;
- **[T]** pending.

| Case | Script | Category (manual, chap. 13) | Network | State |
|---|---|---|---|---|
| `integration` | `integration_offline.py` | functional; format compatibility | none (blocked in the process) | [C] `results/integration_offline.json` |
| `lw_origin` | `longwave_origin.py` | scientific limitation of a method | none | [C] `results/lw_origin.json` |
| `om_conventions` | `providers_open_meteo.py` | provider conventions | Open-Meteo archive, free, < 1 MB | [C] `results/om_conventions.json` |
| `om_precipitation` | `providers_open_meteo.py` (Río Toro) | provider conventions | Open-Meteo archive, free, < 1 MB | [C] `results/om_precipitation.json` |
| `arco_live` | `providers_arco.py` | provider access and reproducibility | ARCO (Google), public, ~102 MB | [C] `results/arco_live.json` |
| `cds_live` | `providers_cds.py`, `providers_cds_values.py` | provider access and conventions | CDS, the user's key, a few kB | values [C] `results/cds_live.json`; the altitude request stayed queued: limitation of the service, closed without it |
| `acquisition_audit` | `acquisition_audit.py` | provider access, coverage, cache, provenance | none (blocked; reads the caches above) | [C] `results/acquisition_audit.json` |
| `eod_conventions` | `providers_ecmwf_open.py` | provider conventions | ECMWF Open Data, free, ~66 MB | [R] |
| `cf` | `cf_files.py` + cfchecker | format (CF-1.7) | none | [R] |
| `musa_open_loop` | `musa_wsl/*.sh` | model compatibility (preliminary) | none | [R] |
| `chm_equivalence` | `chm_forcing_equivalence.py`, `chm_compare.py` | model format compatibility | none (the direct comparison ran on the cluster, reading the file in place) | against the original [C]; against the CF file CHM 1.5.4 ran with [C] `results/chm_equivalence*.json` |
| `chm_run` | `chm/PROCEDURE.md` (Spanish), `chm/aceptacion.sh` | model compatibility | NLHPC, authorised by the user | case A [C] identical output `results/chm_acceptance_A.json` |
| `wrf_saag_live` | `providers_wrf_saag.py` | provider access and conventions (v0.3) | NCAR GDEX, public, ~210 MB | [C] `results/wrf_saag_live.json` |
| `cr2met_live` | `providers_cr2met.py` | provider access, versions, cache (v0.3) | CR2 server, public, ~130 MB | [C] `results/cr2met_live.json` |
| `wrf_saag_regrid` | `regrid_wrf_saag.py` | projected regrid: conservation, stamps, provenance, CHM file (v0.3) | NCAR GDEX, public, ~390 MB | [C] `results/wrf_saag_regrid.json` |
| `gdal_conservation` | `gdal_conservation.py` | whether GDAL resampling conserves mass (v0.3) | none | [C] `results/gdal_conservation.json` |
| `hres_archive_live` | `hres_archive_live.py` | archive: resume, no duplicates, integrity (v0.3) | ECMWF Open Data, ~18 MB | [C] `results/hres_archive_live.json` |
| `hres_archive_estimates` | `python -m forkairos.hres_archive estimate` + one measured run at 0.1 degree | archive: traffic, storage, mirror history (v0.3) | ECMWF Open Data, ~57 MB | [C] `results/hres_archive_estimates.json` |
| `bench_wrf_download` | `bench_wrf_download.py` + `slurm/bench_wrf_download.sh` | performance and reliability of downloads (v0.3) | NCAR GDEX ~2.3 GB per run; NLHPC | [C] 2, 4 and 8 simultaneous requests; equivalence, resume, reuse `results/bench_wrf_download.json` |
| `wrf_archive` | `wrf_archive_check.py` | integrity and coverage of a downloaded archive (v0.3) | NCAR GDEX 12.3 GB; NLHPC | [C] June 2020, 8 basins and El Yeso: archive complete `results/wrf_archive_2020-06.json`; the 9 domains prepared and exported to CHM with the user's treatment `results/wrf_domains_2020-06.json` |
| `q2_negative` | `q2_negative_compare.py`, `wrf_archive_check.py` | product values, treatments against neighbours (v0.3) | NCAR GDEX 1.5 GB (2 original files); NLHPC | [C] negative `Q2` is in the product; treatments compared; near-zero `Q2` found `results/q2_negative_2020-06.json`; treatment chosen by the user |
| `chm_humidity_preserve` | `chm/aceptacion.sh` (cases `C_rh`, `P_rh`) | how CHM uses `rh` above 100 % (v0.3) | NLHPC | code and MeteoIO 2.8.0 binary [C]; runs `clip` and `preserve` compared [C] `results/chm_humidity_preserve.json` |
| `chm_acceptance_wrf` | `chm_acceptance_wrf.py` + `chm/aceptacion.sh` | model compatibility with a projected source (v0.3) | NCAR GDEX ~1.3 GB; NLHPC | [C] runs through the app path with the humidity policy `clip`; SWE extremes traced to CHM's avalanches, mass balance closed `results/chm_acceptance_wrf*.json` |

## Data (`local_data.json`)

Copy `local_data.example.json` to `local_data.json` (it is ignored by git) and point each entry to
your copy of the data:

- the ARCO ERA5 cache (`.cache_era5_arco`, written by the adapter);
- the El Yeso DEM (`fase0_escala`, read only);
- the HRES-MBCn forcing of M. Courard (read only);
- the Río Toro basin and NASADEM tile of the app jobs;
- three format-1 outputs of v0.1.

## integration: offline end to end on real data

```
python verification/integration_offline.py local_data.json OUT [yeso,hres,old,toro,toro_sep]
```

`socket.connect` is replaced at import, so any attempt to download fails the case. Results of
29-dic-2026 (`results/integration_offline.json`):

**El Yeso, ARCO ERA5, 1–6 Jul 2020, levels 700/600/500, D-011 box at 200 m.** Validation is clean.
Each of the following is identical: the native roundtrip, incremental against whole scaling, and
a second run from the cache (data and attributes). CHM refuses the scaled grid; it writes the
native grid. MuSA files are written. The 3 × 3 mask written here is the one the MuSA open loop used.

**HRES-MBCn (local).** The variable history is kept, and the CHM and MuSA files are written.

**Format-1 files.** All three are refused on opening. Two are migrated, because their provenance
establishes the conventions. The scaled one is refused, because its methods changed.

**Río Toro, ARCO ERA5, Apr–Sep 2026, five levels, NASADEM, 500 m grid of 2852 cells.**
- April–August scaled incrementally: Python peak 1148 MB, 263 MB file, no validation error.
- July: incremental and whole are identical.
- App MuSA export: 1869 active cells; Python peak 966 MB with `chunk_days=31` and 260 MB with 7,
  with the same files.
- September (`toro_sep`) with the default longwave stops: rlds 48.65 < 50, and no partial file
  is left. With `rlds_method="sky_view"` it is written (rlds 104.9–293.1).

  This is the known limitation of the longwave altitude correction; see `lw_origin` and the
  manual, chapter 13.

Peaks are what `tracemalloc` sees: memory allocated by Python and NumPy, not that of the
NetCDF/HDF5 libraries.

## lw_origin: where the Río Toro longwave case comes from

```
python verification/longwave_origin.py OUT/toro/result.nc
```

The source holds a genuine extreme state: at the hour of the case, ERA5 relative humidity at
550 hPa averages 0.11 % (minimum 0.009 %).

The cause is in the method:
- the "cloud part" (all-sky minus clear-sky emissivity at the source) is negative in 55 % of the
  values with Konzelmann and 30 % with Gubler;
- TopoSCALE carries this part to the target unclipped, and so does TopoPyScale, MIT, commit
  f3076fd45f, `toposcale_core.longwave`;
- at a very dry target this gives an emissivity under 0.2.

The case is kept as a test in `tests/test_longwave_limitation.py`. The method is optional and
can be switched off (`rlds_method`). Without it, an invalid result is refused, never written.

## om_conventions: Open-Meteo ERA5 against ARCO ERA5

```
python verification/providers_open_meteo.py OUT ARCO_CACHE
```

Same nodes, El Yeso, 1–6 Jul 2020 (`results/om_conventions.json`).

- **Time.** `rsds` is the same at the same stamp (max 0.5 W m⁻²), and differs by up to 190 W m⁻²
  shifted one hour either way. The value at a stamp is the preceding hour [C].

  `pr` says nothing here: there was no precipitation in those days. It is checked in
  `om_precipitation` below.
- **2 m humidity.** `relative_humidity_2m` matches Magnus over liquid water from its own T and Td
  (max 0.87 %), against 19.6 % on an ice basis, with 73 % of the hours below −10 °C. The basis is
  liquid water [C].

  This holds for the `era5` model only (`open_meteo.HUMIDITY_CHECKED`); the other models stay
  unverified [T].
- **Pressure.** `surface_pressure` is not ERA5's `sp`. It is 2.5–3.5 hPa lower on average,
  up to 12 hPa. This is recorded in the provenance.

## om_precipitation: Open-Meteo precipitation timing, in a period with rain

```
python verification/providers_open_meteo.py OUT ARCO_CACHE <Río Toro basin.gpkg> 2026-07-16 2026-07-21
```

Run on 29-dic-2026, after the user authorised it (`results/om_precipitation.json`).

The case is a frontal event in Río Toro: rain in 98 % of the hours, 231 mm per cell on average,
up to 6.5 mm in one hour. On the 12 shared nodes, 144 hours, Open-Meteo `era5` against ARCO ERA5:

- `pr` at the same stamp: RMSE 0.029 mm/h. That is the rounding of Open-Meteo to 0.1 mm
  (0.1/√12 = 0.029).
- `pr` shifted one hour either way: 0.33 mm/h.
- Totals: 231.43 mm against 231.25 mm.

The value at a stamp is the precipitation of the preceding hour [C], for `era5`. Radiation and
2 m humidity repeat the El Yeso result: RMSE 0.2 W m⁻² against 55 shifted, and humidity over
water within 0.88 %.

## arco_live: ARCO ERA5 downloaded live, against the cache

```
python verification/providers_arco.py OUT ARCO_CACHE [DAY]
```

Run on 29-dic-2026, after the user authorised it (`results/arco_live.json`). One day (2020-07-03),
`tas` and `pr`, El Yeso box: 52 requests, 101.9 MB. Each chunk is one global hour.

- 24 stamps, from 01:00 to 00:00 of the next day; the coverage attributes are right; validation
  is clean.
- `tas`, `pr` and `orog` are **identical** to the copy of the same day that the app had
  downloaded on 23-dic-2026, with the same coordinates and stamps.

The network test `tests/test_adapter_era5_arco.py::test_real_day` downloads the same day with
`pr` only (~65 MB).

## cds_live: ERA5 from the CDS, one day, against ARCO

```
python verification/providers_cds.py OUT ARCO_CACHE [DAY]
```

Authorised by the user on 29-dic-2026, with the key already configured; the script never reads
or prints it. It sends two requests for 2020-07-03, `tas` and `pr`, El Yeso box: the day with its
closing stamp, and the altitude. The day arrived (35 kB) in 23 s. The altitude request (one
geopotential field) was accepted at 18:23 UTC and was still queued, not started, at 20:45 UTC; the
client was stopped then, and the case is closed without it.

Without the altitude the intermediate format cannot be built (`orog` is required), so the values
were compared raw with `providers_cds_values.py CDS_DAY_FILE ARCO_CACHE` (offline):

- the 24 stamps of 2020-07-03 (01:00 to 00:00) are the same;
- `t2m` against ARCO `tas`: at most 0.001 K apart (1.65 K shifted one hour);
- `tp` against ARCO `pr`: at most 0.0003 mm/h apart (0.24 mm/h shifted one hour), so the hour ends at
  the stamp, as for ARCO.

Not done: the intermediate file from the CDS, its validation and `orog`. They depend on the CDS
queue, which in this session did not start a one-field request in over two hours. That is a
limitation of the service, not of the adapter, whose request and conversion are covered by the
offline tests with a simulated client.

## acquisition_audit: what each provider returned, checked the same way

```
python verification/acquisition_audit.py WORK CASES.json
```

Offline: the network is blocked and only the caches of the live checks are read. Cases on
29-dic-2026: ARCO (2020-07-03), Open-Meteo `era5` at El Yeso (1–6 Jul 2020) and at Río Toro
(16–21 Jul 2026). For each, every check passed (`results/acquisition_audit.json`):

- the requested variables were all received, plus `orog`;
- every hourly stamp from start 01:00 to end+1 00:00, and the coverage attributes;
- the cell edges contain the requested box;
- canonical units, validation without errors, accumulated variables non-negative. The provider's
  convention is quoted with its own mark; the audit declares none;
- no missing values;
- the whole fetch answered from the cache with the network blocked, twice, identical;
- the intermediate file written, its record matching (`provenance.check`, checksums), reopened,
  equal to float32 precision.

## eod_conventions: ECMWF Open Data, one real day

```
python verification/providers_ecmwf_open.py OUT [DAY]
```

Recorded on 29-dic-2026 for 2025-07-01 and 700 hPa: 99 byte-range requests, 65.8 MB.

- The day has eight 3-hour steps, 03:00 to 00:00 of the next day, and the coverage attributes
  are right.
- The relative humidity on levels is GRIB `paramId` 157 "Relative humidity", in %
  (`tablesVersion` 34) [C].
- Its phase basis (mixed water/ice below 0 °C, as in the IFS) is the documented IFS convention.
  It was not checked numerically [H].

Open Data keeps only recent runs, so the default day will stop working; pass a newer `DAY`.

## cf: cfchecker on the written files

```
python verification/cf_files.py OUT [an old format-1 file]
cfchecks OUT/*.nc
```

Result recorded on 29-dic-2026, cfchecker 4.1.0, CF-1.7: 0 errors and 0 warnings on the
geographic, projected, points and migrated real file. `tests/test_cf.py` repeats it when
`FORKAIROS_CFCHECKS` points to the `cfchecks` executable.

The isolated environment (342 MB, outside every other environment) was made with:

```
conda create -p <env> -c conda-forge --override-channels ^
      python=3.12 cfchecker cfunits netcdf4 "libblas=*=*openblas"
```

On Windows it needs `Scripts`, `Library/bin` and the env root on `PATH`, and
`UDUNITS2_XML_PATH=<env>\Library\share\udunits\udunits2.xml`.

## musa_open_loop: MuSA/FSM2 reads a forkairos forcing (WSL)

This is a preliminary compatibility check, **not** a scientific validation: one member, no
assimilation, 9 cells, 6 days.

```
bash verification/musa_wsl/setup_env.sh /mnt/c/.../SPTC/external/MuSA                 # once
bash verification/musa_wsl/run_open_loop.sh /mnt/c/.../OUT/yeso/musa
bash verification/musa_wsl/read_results.sh
```

The setup makes its own conda prefix in `~/forkairos-check/env` (974 MB) from the user's
miniconda. It copies MuSA from `SPTC/external/MuSA`, read only, at commit
`caa66852f0c830652c246ea9d5c5de6567054c04`. FSM2 is compiled by MuSA with the system gfortran
9.4. Nothing else in WSL is touched.

The run uses `deterministic_OL`, distributed, sequential, `dates_obs = []`.

Result recorded on 29-dic-2026: 144 hourly steps per cell, from 2020-07-01 01:00 to 07-07 00:00,
no NaN, SWE about 98 mm at the end.

## chm_equivalence: the CHM forcing against one CHM 1.5.4 already ran with

```
python verification/chm_forcing_equivalence.py forz_ECMWF_ElYeso.nc OUT [--start S --end E] [--reference CF.nc]
```

Exit status 0 when every comparison run passes, 1 otherwise.

SnowDA7 turned M. Courard's HRES-MBCn forcing (md5 `d51bd91ebafd690f9e0b8a49ac91991f`) into CF for
CHM 1.5 by changing names and metadata only. `chm-da` ran CHM 1.5.4 with it.

Two comparisons, kept apart:

1. **Against the original** (always run). The original, passed through forkairos (`local` adapter,
   `chm` writer), gives the same values at the same stamps, July 2020, 16 × 14 cells, 744 steps, for
   `t`, `t_lapse_rate`, `rh`, `p`, `u`, `vw_dir`, `press`, `Qsi` and `z`: maximum difference
   ≤ 3·10⁻¹⁴. Result: `results/chm_equivalence.json`.
2. **Against the CF file CHM 1.5.4 read** (`--reference`). `chm_compare.compare()` checks what CHM
   1.5.4 reads, taken from its source at tag 1.5.4 (`CF_names.hpp`, `netcdf.cpp`, `metdata.cpp`):
   - time coordinate, readable units, calendar, the same stamps and step, and coverage of the period;
   - latitude and longitude;
   - the variables CHM sees through their `standard_name`, with no duplicate;
   - per variable: dimensions, the effect of the unit string in CHM, missing values and values.

   Tolerances: values `|a − b| ≤ 1e-9 + 1e-9·|b|`, so that a float64 round trip (~1e-14) passes and a
   float32 rounding (relative 6e-8) fails. Coordinates: 1e-5 degree, against a grid of 0.05°. The unit
   strings matter only where CHM converts: `p` in `m` (×1000), `t` in `K` (−273.15), `rh` in `1`
   (×100). Any other string is ignored, so `W m-2` and `Wm-2` for `Qsi` are the same for CHM; the
   difference is reported under `info`. The lapse rate (`t_lapse_rate`) is compared like any value.
   So are precipitation (mm per hour, `mm/hr` in both, with no ×1000) and wind (`U_R` speed, and
   `vw_dir` as the direction it comes from).

   **Direct comparison, 29-dic-2026** [C]: against SnowDA7's `data/forcings/forz_ECMWF_ElYeso_cf.nc`,
   read in place on the cluster (md5 `fa3ad8bca07ad1df7590556a3c0526b8`, checked). The forkairos file
   covers 2020-06-16 01:00 to 2020-08-01 00:00 (1104 stamps). Every check passes; the largest value
   difference is 2.8·10⁻¹⁴ (`t`). The only difference reported is the `Qsi` unit string, which CHM
   ignores. Result: `results/chm_equivalence_direct.json`. The reference file was not copied, so
   SnowDA7's data are not duplicated.

   Before that, the comparison was exercised against a local reconstruction built with SnowDA7's own
   `convertir()` (`chm/reconstruct_snowda7_cf.py`; `results/chm_equivalence_reconstruction.json`).
   `tests/test_chm_compare.py` checks that each difference that matters to CHM fails.

## wrf_saag_live: WRF-SAAG from NCAR GDEX, El Yeso, one rainy day (v0.3)

```
python verification/providers_wrf_saag.py OUT [DAY=2020-07-04]
```

Recorded on 29-dic-2026: the day (tas, pr, rsds) came as 26 cut files, 147.8 MB of byte ranges
in 223 s; the grid latitude/longitude ~6.5 MB once; the control fields ~60 MB.

- Access: HTTPS byte ranges answer; the THREDDS catalog (502), OPeNDAP (503) and the AWS bucket
  of the registry (404) do not.
- Grid: forkairos Lambert coordinates against XLAT/XLONG, up to 2.3 m.
- The intermediate passes validation, without missing values. A refetch with the network
  blocked is identical, the round trip differs by 0, and `crs` is written.
- Precipitation window: `PREC_ACC_NC(t)` against the growth of `SNOW` (night, below freezing)
  gives RMSE 0.013 mm for t−1→t and 1.40 mm for t→t+1, so it is the hour ending at the stamp
  [C]. `ACRAINLSM + ACSNOWLSM` equals it at the same stamp (0.03 mm).
- Shortwave: the bucket difference against SWDOWN at the ends of the same hour gives RMSE
  32 W m-2, against 108 (hour before) and 97 (hour after) [C].
- Wind: the COSALPHA/SINALPHA angle equals the direction of the grid x axis measured from
  XLAT/XLONG within 0.04 degree (9.4 degree with the opposite sign) [C].

## wrf_saag_regrid: WRF-SAAG onto the CR2MET grid and into a CHM file (v0.3)

```
python verification/regrid_wrf_saag.py OUT [DAY=2020-07-04]
```

Recorded on 29-dic-2026: the CHM variables for one day, 391.8 MB of byte ranges in 392 s
(`max_mb=600`). The 7 × 7 Lambert cells went onto 4 × 5 CR2MET cells (0.05 degree).

- Precipitation mass, overlap-weighted over the target cells: relative difference 4e-16
  between source and target.
- Weights recomputed with 64-point edges: within 7e-8.
- The weights use planar areas in the Lambert plane, which is an approximation. Here the geodesic
  over planar area of the target cells is 1.0603–1.0614; a spread of 0.1 % is what that
  approximation can move between cells. This holds for this case only. It is not generalised to
  other domains or projections without checking them.
- Stamps and coverage attributes are identical. No missing values. Validation passes and `crs`
  is replaced by `regridded_from_crs`.
- The CHM file has the expected variables and 24 steps (01:00 → 00:00), and its provenance
  checks. The native result stays valid.

## gdal_conservation: does GDAL resampling conserve mass? (v0.3)

```
python verification/gdal_conservation.py OUT
```

A random field on 30 × 30 Lambert cells was resampled to 460 CR2MET cells (GDAL 3.9.3,
rasterio 1.4.3). Each result was compared with the exact overlap (64-point edges). The maximum
error over the mean was:
- `forkairos.regrid`: 1e-6;
- GDAL `average`: 0.39;
- `sum`/area: 0.15;
- `bilinear`: 0.63.

GDAL is not used for precipitation.

## cr2met_live: CR2MET versions, El Yeso (v0.3)

```
python verification/providers_cr2met.py OUT
```

Recorded on 29-dic-2026, ~130 MB (seven monthly national files).

- Months on the server per version and variable (the readme differs in places; see
  `docs/desarrollo/FUENTES_v03.md`).
- `v2.5_best` records its source month by month: Dec 2021 → v2.5, Jan 2022 → R1,
  Nov 2026 → NRT. Its Dec 2021 equals v2.5 itself (difference 0).
- No missing values in the box. The units come from the files (mm/day, Celsius). The cache
  works with the network blocked, and the provenance record of the written file passes.
- `tmax == tmin` in 9–18 % of the cell-days of Dec 2021 / Jan 2022 in the box: a property of
  the product, kept as it is.

## hres_archive_live: one controlled run of the HRES archive (v0.3)

```
python verification/hres_archive_live.py OUT [RUN=2026-12-28T00]
```

Recorded on 29-dic-2026: El Yeso, 0.25 degree, steps 0–12 h, 8 fields.

- The first update made 40 requests (17.9 MB) and wrote `run.nc` (43 kB) and its manifest.
- The second update made 0 requests. `verify` found no problems, and the status lists the
  next day as missing.
- The measured traffic per field (0.42–0.45 MB at 0.25 degree, 1.95 MB at 0.1 degree), the
  yearly scenarios and the mirror history are in `results/hres_archive_estimates.json` and
  `FUENTES_v03.md` §7. Example: El Yeso at 0.1 degree, runs 00/12 to 144 h, 8 fields, moves
  764 MB per run and 545 GB a year, and stores ~65 MB a year.
- Nothing was scheduled.

## chm_acceptance_wrf: CHM 1.5.4 with a WRF-SAAG forcing (v0.3)

```
python verification/chm_acceptance_wrf.py WORK [START END] [--compare OLD.nc]     # the app path only
python verification/wrf_forcing_checks.py CACHE RESULT.nc FORCING.nc [HRES.nc] OUT.json
python3 chm/armar_json_fk.py W_wrf.json W_diag FORCING W_diag/W_diag.json --outputs swe,p_snow,...
python3 chm/balance_ugrid.py W_diag/W_diag.nc --json balance.json
```

Authorised by the user. WRF-SAAG 2020-06-17..19 over the CHM mesh of El Yeso (30 × 24 Lambert
cells), prepared **only with the operational path** (the app's download job, then
`app.core.export_chm`): 0.04 degree (25 × 24 cells), constant lapse rate 0.0065 K/m.

- **Humidity.** `Q2` is supersaturated in the product: `hurs` over liquid water reaches 144 %
  (689 of 51,840 native values above 105 %, between 1294 and 5129 m; a hand computation from `Q2`,
  `T2`, `PSFC` agrees: `results/chm_acceptance_wrf_refused.json`). With the default humidity policy
  `error` the download job stops and names the policy `clip`. With `clip` the result keeps the
  product's values (md5 unchanged by the export) and the forcing has `rh` ≤ 100 %: 2572 of 43,200
  values limited, recorded in the provenance. One calm hour: `undefined_direction="persist"`.
  The forcing equals the earlier one made with a test-only clip within 4e-6 (float32 of the
  intermediate file) (`results/chm_acceptance_wrf_forcing.json`).
- **The forcing against the raw WRF-SAAG files** (`results/chm_acceptance_wrf_forcing_checks.json`,
  read with netCDF4, not the adapter): precipitation 103.5 mm raw and 103.2 mm in the forcing over
  the mesh box, hourly correlation 0.9999 at lag 0 (0.955 at ±1 h); wind 57.2 m/s raw and 54.3 m/s
  in the forcing (bilinear smooths, does not amplify); no correction added by forkairos. HRES in
  the same hours: 33.5 mm and 19.4 m/s.
- **CHM runs on NLHPC** (`results/chm_acceptance_wrf.json`), all clean exits, empty error output,
  nothing written in SnowDA7:
  - `W2_op` (job 19875293, 144 s): the case A configuration with the WRF dates. Same as the earlier
    W run within CHM's 4-digit output quantization (largest `swe` difference 2.1 mm on 9.5 m);
    no NaN, no negative SWE.
  - `W_diag` and `A_diag` (jobs 19876304-5): the same configuration with more outputs (snowfall,
    transport, avalanche, wind), for WRF and for the HRES forcing of case A in the same hours.
    A first attempt also asked for `sum_melt` and `sum_snowpack_subl`, which no module of this
    configuration gives: CHM refused at start (kept in `~/forkairos_aceptacion/fallidos`).
- **The extreme SWE increases (up to 3.65 m in an hour) are the model's behaviour with this
  forcing, not an error of the preparation.**
  - Mass balance over the 970 km² mesh: the SWE change, 134.80 mm, equals snowfall 126.59 mm plus
    wind transport 8.13 mm (residual 0.07 mm). HRES: 37.04 = 36.16 + 0.05 (residual 0.83 mm).
  - In the face-hours rising more than 100 mm (0.2 %; 4338 faces, 2.9 % of the area, 2460-6108 m)
    snowfall explains 3 % of the rise and wind transport 10 %; the other 87 % is in face-hours
    where CHM's `snow_slide` reports an avalanche deposit. With HRES this happens in one face.
  - Why with WRF: 3.5 times the snowfall of HRES on the mesh, and stronger wind, which CHM's
    WindNinja (`Max_spdup` 100000 in this configuration) raises on the mesh to 110 m/s (HRES 41).
  - Not established: whether those deposits are realistic [H], and the unit of
    `delta_avalanche_mass`, which is signed but does not equal the SWE change of the face [T].
    Choosing CHM's parameters (WindNinja speed-up, `snow_slide`) is the user's decision; forkairos
    corrects neither wind nor precipitation.

## bench_wrf_download: WRF-SAAG downloads with 2, 4 and 8 simultaneous requests (v0.3)

```
sbatch --mail-type=BEGIN,END,FAIL --mail-user=YOU bench_wrf_download.sh   # D2= D4= D8= choose the days
python verification/bench_wrf_download.py run|reuse|compare ...           # what the job calls
```

Asked by the user, 30-dic-2026, NLHPC node mn001 (one task, 4 cores, 4 GB), the cluster's
python3 3.12 (h5py, requests, xarray; no MPI, Dask or fsspec). One job: the runs go one after
the other, never more than 8 requests to NCAR GDEX at once (its limit is 10 per user). Each run
is one day of the eight CHM variables for the window that holds the 8 CAMELS-CL basins (5 km
margin) and the El Yeso mesh box: 26 hourly files (the day and the next hour). Each number of
workers gets a day not downloaded before, since GDEX is served through a cache (OSDF).

Two versions were measured (`results/bench_wrf_download.json`, `first` and `second`):

| | 2 | 4 | 8 | 2, same day as 8 |
|---|---|---|---|---|
| **first** (c093f2d; job 19880359) time | 245 s | 406 s | 207 s | 445 s |
| traffic / failed attempts | 750 MB / 0 | 755 MB / 1 | 752 MB / 4 | 752 MB / 2 |
| **second** (pipeline; job 19882337) time | 289 s | 150 s | 77 s | 273 s |
| traffic / failed attempts | 423 MB / 2 | 419 MB / 0 | 416 MB / 0 | 416 MB / 3 |
| rate | 1.5 MB/s | 2.8 MB/s | 5.5 MB/s | 1.5 MB/s |
| peak memory: main + each metadata process | 389 + 360 MB | 458 + 2 × 359 MB | 614 + 4 × 381 MB | 360 + 360 MB |

- **Why the first version did not scale.** h5py runs one call at a time even from threads, and
  reading a file's structure is a chain of about 21 requests (about 8 s per file): the time was
  that chain, and the workers only added waiting (the variation between servers' days hid the
  rest). It also read the structure in 1 MB blocks: 357 of the 750 MB per day.
- **The second.** The structure is read in `workers // 2` separate processes (stdlib
  `ProcessPoolExecutor`, spawn; they take their share of the `workers` requests), the data blocks
  in threads, the structure blocks are 64 KB: 31 MB of structure per day instead of 357. Time
  falls almost in proportion to the workers (3.8 times from 2 to 8). The data itself is ~385 MB
  per day because HDF5 chunks are 1014 × 736 cells; what is stored is 12.1 MB per day.
- **Failed attempts** are retried (5 times, with a pause); none was left failed. No error from GDEX.
- **Equivalence.** The day of 8 again with 2 (second): 25 hourly files identical in bytes and
  arrays. The resumed cache (second, 2020-06-17) against a cache made by the 29-dic version for
  the El Yeso window: 25 files, identical arrays, cut to that window.
- **Interruption and resume.** `timeout -s TERM 40` and the same command again. First version:
  23 locks left by the stopped process (all files were locked at the start); the second pass
  took them over (same host, process gone) and finished. Second version: no lock left (a file is
  locked only while it is in flight), 2 files kept, 23 downloaded and 3 cached on the second pass.
- **Reuse for nearby basins.** Each of the 9 domains alone, through `wrf_saag.fetch` with a real
  HTTPS source and `max_mb=0`, from the cache of 8: 0 bytes, 0 requests, the 26 files cut in
  about 1.5 s each, with the attribute `cut_from`. A window not contained in a cached one, or
  missing a variable, is downloaded (tests).
- **Storage.** Each cache: 27 files, 12.1-12.6 MB (with the static fields); the window file of
  latitudes and longitudes 7 MB once.
- Not measured: more than one job at once (not advised: the limit is per address), days far
  apart in the period, other sites.

## wrf_archive: WRF-SAAG June 2020 for 8 basins and El Yeso, on NLHPC (v0.3)

```
sbatch --mail-type=BEGIN,END,FAIL --mail-user=YOU descarga_wrf_saag.sh      # cluster folder, not in the repo
python verification/wrf_archive_check.py CACHE 2020-06-01 2020-06-30 597,791,434,478 --basins ROOT \
    --json OUT.json --manifest md5.txt
```

Authorised by the user, 30-dic-2026. Code: a clone of `origin/v0.3` at 3ff5384 on the cluster;
the job follows `examples/slurm_wrf_saag.sh` (one job, 8 requests, `forkairos prefetch-wrf`, then
`forkairos fetch` of each domain from the cache with `--max-mb 0` and the humidity policy
`clip`). Shared cache in the user's home (GPFS, quota 2 TB as the user states; no scratch).

- **Download** (job 19893211, node mn015, 5 cores): the window of the 9 domains (rows 597-791,
  columns 434-478), the 10 default variables, 722 files (2020-06-01 00:00 to 07-01 00:00 and the
  static fields). 12,252 MB in 2447 s (5.0 MB/s): 926 MB of HDF5 structure and 11,326 MB of
  chunks, 23,474 requests, 53 failed attempts, all retried. Estimated before: 14,315 MB (the
  estimate is on the safe side); each domain alone would have been 128,831 MB. Peak memory
  (Slurm MaxRSS) 1.3 GB.
- **Integrity** (`wrf_archive_check.py`, read only): 721 of 721 hours, every file opens and has
  the 11 raw fields with the window's shape, its stamp and finite values; the accumulated
  radiation never decreases; no `.lock` or `.part` left; an MD5 manifest of the 721 files (kept
  on the cluster, for backups).
- **Storage**: the window's files 184 MB for the month; the cache, with the files cut for each
  domain, 616 MB (2889 files).
- **Each domain from the cache** (722 files cut, 0 MB and 0 requests each, 28-42 s):
  La Laguna, Estero Derecho, Maule en Los Baños, Longaví and Renegado: 720 hours from
  2020-06-01 01:00 to 07-01 00:00, none missing, no missing values (only `sfcWindDir` in a
  few calms), the cells cover the polygon (117-360 cells). `hurs` above 100 % in all of them
  (max. 123-164 %), kept in the result with the policy `clip`.
- **Found: negative `Q2` in the product.** 55 values in 27 hours (2020-06-05 20:00 to 06-26
  15:00) and 32 cells of the window, down to -0.00137 kg/kg. The validation refuses the `huss`,
  `hurs` and `tdps` that follow from them, under any humidity policy: **Juncal, Maipo en San
  Alfonso, Olivares and the El Yeso mesh were not prepared for June 2020.** The download job
  ended `FAILED` for that reason (the download had finished); job 19893879 prepared the rest. How
  to treat negative `Q2` is the user's decision [T]; nothing was changed.

## q2_negative: WRF-SAAG's negative and near-zero `Q2` (v0.3)

Asked by the user, 30-dic-2026, before any treatment is approved. Nothing in the cache changes.

- **The values are in the product** [C]. Two complete original files (2020-06-13 18:00 and
  06-26 15:00, 754 and 746 MB, job 19894404, MD5 in the result) read with netCDF4 with masking and
  scaling off, no forkairos code: `Q2` is `float32` with no scale or offset ("QV at 2 M", kg kg-1,
  zlib); the 11 raw fields in the window are bit-identical to the cache. Over the whole South
  America grid these hours have 3 and 1 negative `Q2`, all inside the basins' window, in warm
  cells (T2 284-287 K) with positive neighbours (3x3 means 1.3-2.9 g/kg).
- **The treatments against the neighbours** (`q2_negative_compare.py`, read only, using
  `forkairos.humidity.treat_negative`): 55 negative values in runs of 1 h (28), 2 h (6 runs),
  4 h (2) and 7 h (1, cell 682/448). Reference: the mean of the valid 8 neighbouring cells in the
  same hour (no treatment uses it). Median absolute difference in `Q2`: `clip_zero` 1.63 g/kg
  (all 55); `interpolate` 0.45 g/kg with `max_gap` 3 h (40 values), 0.59 with 6 h (48), 0.89 with
  12 h (55). By run length (12 h): 1 h 0.46 against 1.22 for `clip_zero`; 2 h 0.38 against 0.95;
  4 h 1.92 against 2.37; 7 h 2.06 against 2.32. In relative humidity: 13 against 17 percentage
  points (the neighbourhood is dry and uneven: median 16.9 %).
- **The policies on the four refused domains** (job 19894457, cache only, a test folder: the
  domains were not prepared): `clip_zero`, `interpolate` 3, 6 and 12 h. With `interpolate`, `huss`
  and `hurs` pass; **all 16 runs still fail**, on `tdps` below 173 K.
- **Near-zero `Q2`** [C]: 188 values at or below 1e-7 kg/kg in the window (114 cells, 91 hours), 4
  exactly 0, 371 at or below 1e-6. In 12 of them (11 cells, 8 hours, T2 248-261 K, `Q2` at most
  1.8e-8) the dew point forkairos derives is below 173 K, the lower bound of the validation; only
  2 are next to a negative value. This is what still refused the four domains.
- **Decision of the user (30-dic-2026).** `error` stays the default. For the user's WRF-SAAG
  forcings: `interpolate` with runs of at most 3 h, `preserve` for supersaturation, `rh` over
  liquid water. WRF-SAAG results no longer carry `tdps` (CHM does not use it; where `Q2` is 0
  there is no dew point): positive `Q2` is never changed however small, and 0 is kept.
  `forkairos.units.dewpoint_from_relative_humidity` still gives it, NaN where `hurs` is 0. A run
  longer than 3 h, or at the edge of the period, is refused, not extrapolated.
- **The nine June 2020 domains** (`results/wrf_domains_2020-06.json`; jobs 19895212 and 19895483,
  cache only, no traffic) [C]: all prepared and exported to CHM (0.04°, `preserve`, water basis,
  `undefined_direction='persist'`), 720 hours each, no NaN in the forcings. Negative `Q2`
  interpolated: Juncal 6 values, Maipo en San Alfonso 1, Olivares 3, El Yeso 5; the other five
  have none in their cells. One `Q2` exactly 0 kept (El Yeso). `hurs` up to 123-164 %, kept.
  The export first failed on NLHPC for six domains: xarray's `ffill` needs bottleneck, which
  forkairos does not require; replaced by a numpy fill with the same result (09548ce).

## chm_humidity_preserve: what CHM 1.5.4 does with `rh` above 100 % (v0.3)

Asked by the user with the humidity policy `preserve`. CHM is not modified.

- **Code** [C] (CHM tag `1.5.4`, commit eec931d; MeteoIO `Atmosphere::vaporSaturationPressure`):
  - the forcing's `rh` enters the stations unchanged;
  - `rh_from_obs` (the module of the El Yeso configuration) takes `e = rh/100 · e_s(T)` at each
    station, fits `e` against altitude, interpolates `e` to each face (IDW, 4 stations),
    converts back with the face's temperature and then limits `rh` to 10-100 %. `kunkel_rh` and
    `rh_no_lapse` limit to 10-100 % too; `Kunkel_monthlyTd_rh` not read in detail [T];
  - FSM (`Qa = rh/100 · Qs`, Magnus over water), PBSM3D (over water), `Sicart_ilwr` (MeteoIO) and
    `Walcek_cloud` (bounds `rh_700` to 0-1) use the face's `rh`;
  - `e_s` of MeteoIO is over ice below 0 °C; forkairos writes `rh` over liquid water. Below 0 °C
    CHM's vapour pressure is then lower than the product's: 5 % at -5 °C, 9.5 % at -10 °C, 18 % at
    -20 °C. This concerns every forkairos forcing (and SnowDA7's file it was checked against), not
    only `preserve` [T: the user's decision].
- **Runs** [C] (`results/chm_humidity_preserve.json`; jobs 19894461-2, mn016, 164 and 158 s,
  clean exits): the case W configuration (W_diag, 17-19 Jun 2020, 88,872 faces, 71 hours) with
  `rh`, `t` and `ilwr` as outputs, with the `clip` forcing (`C_rh`) and with the `preserve` one
  (`P_rh`; the same file but `rh`: 2572 of 43,200 values above 100 %, max. 134.7 %).
  - Face `rh` never exceeds 100 % in either (`rh_from_obs` limits it): 8.0 % of the face-hours at
    100 % with `clip`, 8.6 % with `preserve`; domain mean +0.06 points; locally up to 55 points,
    because the altitude fit of `e` changes with the stations' values.
  - `t`, `p`, `p_snow` and the wind are identical. `ilwr` +0.045 W m-2 on average (`Sicart_ilwr`
    uses `rh`).
  - Domain means at the end: SWE 134.81 and 134.79 mm, sublimation -52.47 and -52.45 mm, wind
    transport 8.14 and 8.12 mm. The mass balance closes in both (residual 0.07 and 0.06 mm).
    Locally SWE differs up to 2.1 m, where avalanches (`snow_slide`) move snow: a small change
    upslope redistributes it.
  - So in CHM 1.5.4 `preserve` against `clip` changes the domain's balance by less than 0.02 %:
    the supersaturation is lost at the faces either way.
- **MeteoIO 2.8.0, the library linked to CHM 1.5.4 on NLHPC** (`ldd` of `CHM`), called through
  ctypes: `vaporSaturationPressure` is over ice below 273.16 K (259.574 Pa at -10 °C, 102.806 Pa
  at -20 °C; over water 287.0 and 126.0 Pa) [C]. `forkairos.writers.chm.meteoio_saturation`
  reproduces it within 2e-3 Pa (test).
- **Optional conversion** (`chm.write(rh_basis="meteoio")`, default `"water"`): writes
  `rh * e_s,water / e_s,MeteoIO`, so `rh_from_obs` and `Sicart_ilwr` get the product's vapour
  pressure back (test); but the face `rh` is then on an ice basis and FSM and PBSM3D, which use
  saturation over water, get 10.5 % more vapour at -10 °C and 22 % at -20 °C. Without it they get
  about the product's vapour and the interpolation and `Sicart_ilwr` get less. No basis is right
  for every CHM module. Decision of the user (30-dic-2026): water by default, `meteoio`
  experimental and chosen explicitly; the inconsistency between CHM's modules is written up
  apart for the CHM team (`docs/desarrollo/CHM_humedad_convenciones.md`).

## chm_run: CHM 1.5.4 on NLHPC with a forkairos forcing (case A)

Authorised by the user on 29-dic-2026. Everything ran in its own directory on the cluster
(`~/forkairos_aceptacion`); from SnowDA7 only the mesh was linked, read-only, and the reference
results were read. Nothing in SnowDA7 was written.

```
python3 chm/armar_json_fk.py <SnowDA7>/results/prueba_version/1.5.4/A/A.json A_fk FORCING A_fk/A_fk.json
sbatch chm/aceptacion.sh A_fk                    # 44 ranks, chm/1.5.4-mpi-zen4-j
python3 chm/compare_ugrid.py A_fk/A_fk.nc <SnowDA7>/results/prueba_version/1.5.4/A/prueba_A.nc
```

- **Reference run:** SnowDA7's version test A (CHM 1.5.4, 2020-06-17 00:00 to 06-24 23:00, no
  initial state, mesh `EY_16dir_T15_V2_perm_mesh`, 44 ranks), made with the CF file above.
- **Configuration:** the same JSON. Only the project name, the output names and `forcing.file`
  changed (`armar_json_fk.py` prints the changes).
- **Run:** job 19865695, 138 s, clean exit, empty error output.
- **What CHM read:** `t`, `t_lapse_rate`, `rh`, `p`, `u` (as `U_R`), `vw_dir`, `press` and `Qsi`, on
  a 14 × 16 grid, hourly, with 4 stations per face. Its log differs from the reference only in the
  forcing path, the file's start and end, and the time epoch (1970 against 1900); the warnings are
  the same.
- **Output:** identical. `swe` and `snowdepthavg_vert` match in all 17,063,424 values each (192
  hours × 88,872 faces), with 0 differences. The Laguna Negra point file and the 44 point
  outputs are byte-identical.

Result: `results/chm_acceptance_A.json`. This shows that CHM 1.5.4 reads a forkairos forcing
and simulates exactly as with the file it already used. It does not validate CHM's physics or the
forcing's quality.
