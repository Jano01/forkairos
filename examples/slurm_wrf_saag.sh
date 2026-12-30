#!/bin/bash
#SBATCH -J forkairos_wrf
#SBATCH -p main
#SBATCH -n 1
#SBATCH -c 5
#SBATCH --mem=8G
#SBATCH -t 12:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --signal=B:USR1@900
#SBATCH -o logs/%x_%j.out
##SBATCH --mail-type=BEGIN,END,FAIL,REQUEUE
##SBATCH --mail-user=tu_correo@ejemplo.cl

# WRF-SAAG for several basins with forkairos on a cluster (Slurm): download once, check, prepare
# each basin and write its CHM forcing. Nothing here is required by forkairos: the same commands
# run on a laptop. Adapt the paths and the period.
#
#   mkdir -p logs && START=2020-04-01 END=2021-03-31 sbatch examples/slurm_wrf_saag.sh
#
# - ONE job downloads at a time: NCAR GDEX allows 10 simultaneous requests per user, and the
#   nodes of a cluster usually reach the internet through the same address. Do not launch job
#   arrays of downloads; use WORKERS=4 (at most 10, counting every download running; 8 if this
#   is the only download: on NLHPC one day took 150 s with 4 and 77 s with 8, and 8 needs about
#   2.2 GB of memory and 5 cores).
# - The cache is shared: put it where every study can read it (FORKAIROS_CACHE or --cache-dir).
#   What is there is never downloaded again, and two jobs on the same cache wait for each other.
# - 15 min before the time limit the job requeues itself (at most MAX_REQUEUE times) and goes on
#   where it stopped; run it again by hand after that.
# - Humidity treatment (choose it; the defaults of forkairos refuse both problems): negative Q2
#   interpolated over runs of at most 3 h, supersaturation kept, rh over liquid water.
set -uo pipefail
# forkairos installed (pip install "forkairos[saag]") gives the command "forkairos"; with only the
# source code: export PYTHONPATH=/path/to/forkairos/src and use "python3 -m forkairos.cli".
command -v forkairos > /dev/null || forkairos() { python3 -m forkairos.cli "$@"; }
export FORKAIROS_CACHE="${FORKAIROS_CACHE:-$HOME/forkairos_cache}" OMP_NUM_THREADS=1
START="${START:-2020-06-01}"; END="${END:-2020-06-30}"; TAG="${START}_${END}"
WORKERS="${WORKERS:-4}"; MAX_MB="${MAX_MB:-20000}"; MAX_REQUEUE="${MAX_REQUEUE:-3}"
BASINS=(outputs/cuencas/*/cuenca/*.gpkg)

requeue() {
  kill -TERM "$child" 2>/dev/null; wait "$child" 2>/dev/null
  [ "${SLURM_RESTART_COUNT:-0}" -lt "$MAX_REQUEUE" ] && scontrol requeue "$SLURM_JOB_ID"
  exit 3
}
trap requeue USR1
run() { "$@" & child=$!; wait "$child"; }       # in the background, so the signal is handled

# 1. the window that contains every basin, once (whole chunks: about the traffic of one basin)
run forkairos prefetch-wrf "${BASINS[@]/#/--basin=}" --start "$START" --end "$END" --workers "$WORKERS" \
    --dry-run > "logs/estimate_${TAG}.json" || exit 4
run forkairos prefetch-wrf "${BASINS[@]/#/--basin=}" --start "$START" --end "$END" --workers "$WORKERS" \
    --max-mb "$MAX_MB" || exit 5

# 2. integrity and coverage of the cache (read only), with an MD5 manifest
W=$(python3 -c 'import json,sys; print(",".join(map(str, json.load(open(sys.argv[1]))["window"])))' \
    "logs/estimate_${TAG}.json")
run python3 verification/wrf_archive_check.py "$FORKAIROS_CACHE/.cache_wrf_saag" "$START" "$END" "$W" \
    --json "logs/archive_${TAG}.json" --manifest "logs/md5_${TAG}.txt" || echo "check: see logs/archive_${TAG}.json"

# 3. each basin from the cache (--max-mb 0: nothing is downloaded), then its CHM forcing;
#    a basin that fails does not stop the others
for b in "${BASINS[@]}"; do
  d="$(dirname "$(dirname "$b")")"
  line=$(forkairos fetch wrf_saag --basin "$b" --start "$START" --end "$END" --work-dir "$d/trabajo" \
      --humidity preserve --negative-humidity interpolate --max-gap-h 3 --workers "$WORKERS" --max-mb 0 | tail -1)
  echo "$line" >> "logs/basins_${TAG}.jsonl"
  res=$(python3 -c 'import json,sys; print(json.loads(sys.argv[1]).get("result") or "")' "$line")
  [ -n "$res" ] && python3 -c '
import sys
from forkairos.app import core
out, _ = core.export_chm(sys.argv[1], "constant", 0.0065, out_dir=sys.argv[2], grid=0.04, humidity="preserve",
                         undefined_direction="persist", rh_basis="water")
print(out)' "$res" "$d/chm/$TAG" || echo "no CHM forcing for $d"
done
