#!/bin/bash
# Short MuSA/FSM2 open-loop run (no assimilation) on the forkairos El Yeso forcing.
# Argument: the musa folder written by integration_offline.py (case yeso). Works in a fresh copy of MuSA under ~/forkairos-check; the forcing is copied in.
set -eu
ROOT="$HOME/forkairos-check"
RUN="$ROOT/run_yeso"
IN="${1:?usage: run_open_loop.sh /mnt/c/.../OUT_DIR/yeso/musa}"
rm -rf "$RUN"
mkdir -p "$RUN"
( cd "$ROOT/MuSA" && tar -cf - . ) | ( cd "$RUN" && tar -xf - )
mkdir -p "$RUN/DATA"/{Obs,Forcing,mask,DEM,INTERMEDIATE,ENSEMBLES,RESULTS,SPATIAL_PROP,REAL_TIME_RESTART}
cp "$IN"/forcing/*.nc "$RUN/DATA/Forcing/"
cp "$IN"/DEM/DEM.nc "$RUN/DATA/DEM/"
cp "$IN"/mask/mask.nc "$RUN/DATA/mask/"
cat >> "$RUN/config.py" << 'EOF'

# ---- forkairos v0.2 check: short open loop, no assimilation ----
numerical_model = "FSM2"
dt = 3600
da_algorithm = "deterministic_OL"
implementation = "distributed"
parallelization = "sequential"
ensemble_members = 1
date_ini = "2020-07-01 01:00"
date_end = "2020-07-07 00:00"
dates_obs = []
save_ensemble = False
EOF
cd "$RUN"
export OMP_NUM_THREADS=1
time "$ROOT/env/bin/python" main.py 2>&1 | tail -40
echo "--- results"
ls -la DATA/RESULTS | head -20
