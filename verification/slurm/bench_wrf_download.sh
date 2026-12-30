#!/bin/bash
#SBATCH -J FK_bench_wrf
#SBATCH -p main
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=4G
#SBATCH -t 01:30:00
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

# Benchmark of WRF-SAAG downloads with 2, 4 and 8 simultaneous requests (verification/README.md,
# bench_wrf_download). One job, one task: the runs go one after the other, so there are never
# more than 8 requests to NCAR GDEX at once (its limit is 10 per user). About 2.3 GB in all.
#
# From the benchmark folder (src/ = forkairos's src, bench_wrf_download.py, basins/*.gpkg, old/ = an earlier cache of
# 2020-06-17 for the El Yeso mesh window):   mkdir -p logs && sbatch bench_wrf_download.sh
set -euo pipefail
ROOT="$(pwd)"
export PYTHONPATH="${ROOT}/src" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
B="${ROOT}/bench_wrf_download.py"            # verification/bench_wrf_download.py, copied here
BASINS=(basins/*.gpkg "bbox:-70.45,-34.05,-69.65,-33.15")
PY=python3
echo "[INFO] $(hostname) $(date -Is) $($PY --version) $(which $PY)"
$PY -c "import requests; r=requests.head('https://data.gdex.ucar.edu/d616000/INVARIANT/wrfconstants_SAAG.nc', timeout=30); print('[INFO] GDEX', r.status_code, r.headers.get('Accept-Ranges'))"

mkdir -p latlon results
$PY -c "from forkairos.adapters import wrf_saag as W; W.latlon_cache('latlon', W.HttpSource(workers=2))"

run() {   # name workers day
  mkdir -p "c_$1"; cp latlon/saag_latlon.nc "c_$1/"
  $PY "$B" run "c_$1" "$2" "$3" "${BASINS[@]}" --json "results/run_$1.json" > /dev/null
  echo "[OK] $1: $(python3 -c "import json;d=json.load(open('results/run_$1.json'));print(d['wall_s'],'s',d['download'].get('MB'),'MB')")"
}
# timing: a different, not yet downloaded day for each number of workers (no warm cache upstream;
# the first run, 30-dic-2026, used 2020-07-01/02/03: change the days for each new run)
D2=${D2:-2020-08-01}; D4=${D4:-2020-08-02}; D8=${D8:-2020-08-03}
run w2 2 "$D2"
run w4 4 "$D4"
run w8 8 "$D8"
# equivalence: the day of w8 again with 2 workers
run w2_again 2 "$D8"
# interruption and resume: SIGTERM after 40 s, then the same command
mkdir -p c_resume; cp latlon/saag_latlon.nc c_resume/
timeout -s TERM 40 $PY "$B" run c_resume 4 2020-06-17 "${BASINS[@]}" > /dev/null 2> results/resume_first.log || echo "[INFO] first pass stopped: $?"
ls c_resume | grep -c "^saag_2020" > results/resume_files_after_stop.txt || true
ls c_resume | grep -E "\.(lock|part)$" > results/resume_leftovers_after_stop.txt || true
$PY "$B" run c_resume 4 2020-06-17 "${BASINS[@]}" --json results/run_resume.json > /dev/null
# reuse: each basin alone, from the cache of w8, through fetch with a real HTTPS source
$PY "$B" reuse c_w8 "$D8" "${BASINS[@]}" --json results/reuse.json > /dev/null
# equivalence of the files
$PY "$B" compare c_w8 c_w2_again --json results/compare_w8_w2.json > /dev/null
$PY "$B" compare c_resume --old old --json results/compare_resume_old.json > /dev/null
du -sm c_* latlon > results/du.txt
echo "[OK] $(date -Is)"
