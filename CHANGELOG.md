# Changelog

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
