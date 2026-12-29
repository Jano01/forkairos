# Verification beyond the test suite

The unit and regression tests (`tests/`, `pytest -m "not network"`) run on synthetic data and
need nothing else. This folder holds the checks that need **real data, the network or another
model**: the scripts, how to run them, the environments they used, and small summaries of their
results. No data, cache or credential is in the repository. Each script says what it reads.

Checked on 29-dic-2026 on branch `v2` (commits up to 3ec79d5), Windows 11. The Python was the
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
| `eod_conventions` | `providers_ecmwf_open.py` | provider conventions | ECMWF Open Data, free, ~66 MB | [R] |
| `cf` | `cf_files.py` + cfchecker | format (CF-1.7) | none | [R] |
| `musa_open_loop` | `musa_wsl/*.sh` | model compatibility (preliminary) | none | [R] |
| `chm_equivalence` | `chm_forcing_equivalence.py` | model format compatibility | none | [C] `results/chm_equivalence.json` |
| `chm_run` | `chm/PROCEDURE.md` (Spanish) | model compatibility | — | [T] awaits the user's authorisation (NLHPC) |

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

  `pr` says nothing here: there was no precipitation in those days. Its convention rests on
  Open-Meteo's documentation [H].
- **2 m humidity.** `relative_humidity_2m` matches Magnus over liquid water from its own T and Td
  (max 0.87 %), against 19.6 % on an ice basis, with 73 % of the hours below −10 °C. The basis is
  liquid water [C].

  This holds for the `era5` model only (`open_meteo.HUMIDITY_CHECKED`); the other models stay
  unverified [T].
- **Pressure.** `surface_pressure` is not ERA5's `sp`. It is 2.5–3.5 hPa lower on average,
  up to 12 hPa. This is recorded in the provenance.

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
python verification/chm_forcing_equivalence.py forz_ECMWF_ElYeso.nc OUT [START END]
```

SnowDA7 turned M. Courard's HRES-MBCn forcing (md5 `d51bd91ebafd690f9e0b8a49ac91991f`) into CF for
CHM 1.5 by changing names and metadata only. `chm-da` ran CHM 1.5.4 with it.

The same original, passed through forkairos (`local` adapter, `chm` writer), gives the same values
at the same stamps, July 2020, 16 × 14 cells, 744 steps. This holds for `t`, `t_lapse_rate`, `rh`,
`p`, `u`, `vw_dir`, `press`, `Qsi` and `z`, with a maximum difference ≤ 3·10⁻¹⁴.

The `standard_name`s are those of SnowDA7. One label differs: `Qsi` units are `W m-2` here and
`Wm-2` there.

## chm_run

See `chm/PROCEDURE.md`. It has not been run. Running CHM on NLHPC needs the user's authorisation.
CHM 1.4.5 is no longer on the cluster; the procedure uses CHM 1.5.4, as SnowDA7 does.
