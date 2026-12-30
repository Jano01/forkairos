#!/bin/bash
#SBATCH -J forkairos_wrf
#SBATCH -p main
#SBATCH -n 1
#SBATCH -c 3
#SBATCH --mem=4G
#SBATCH -t 04:00:00
#SBATCH -o logs/%x_%j.out
##SBATCH --mail-type=BEGIN,END,FAIL
##SBATCH --mail-user=tu_correo@ejemplo.cl

# WRF-SAAG for several basins with forkairos on a cluster (Slurm). Nothing here is required by
# forkairos: the same commands run on a laptop. Adapt the paths and the period.
#
#   mkdir -p logs && sbatch examples/slurm_wrf_saag.sh
#
# - ONE job downloads at a time: NCAR GDEX allows 10 simultaneous requests per user, and the
#   nodes of a cluster usually reach the internet through the same address. Do not launch job
#   arrays of downloads; use --workers 4 (at most 10, counting every download running; 8 if this
#   is the only download: on NLHPC one day took 150 s with 4 and 77 s with 8, and 8 needs about
#   2.2 GB of memory and 5 cores: -c 5 --mem=4G).
# - The cache is shared: put it where every study can read it (FORKAIROS_CACHE or --cache-dir).
#   What is there is never downloaded again, and two jobs on the same cache wait for each other.
# - If the job is stopped (time limit, scancel), run it again: it continues where it stopped.
set -euo pipefail
# forkairos installed (pip install "forkairos[saag]") gives the command "forkairos"; with only the
# source code: export PYTHONPATH=/path/to/forkairos/src and use "python3 -m forkairos.cli".
command -v forkairos > /dev/null || forkairos() { python3 -m forkairos.cli "$@"; }
export FORKAIROS_CACHE="${FORKAIROS_CACHE:-$HOME/forkairos_cache}"
START=2020-06-01
END=2020-06-30
BASINS=(outputs/cuencas/*/cuenca/*.gpkg)

# 1. the window that contains every basin, once (whole chunks: about the traffic of one basin)
forkairos prefetch-wrf "${BASINS[@]/#/--basin=}" --start "$START" --end "$END" --workers 4 --dry-run
forkairos prefetch-wrf "${BASINS[@]/#/--basin=}" --start "$START" --end "$END" --workers 4 --max-mb 20000

# 2. each basin from the cache (no download), as a job of the app in its own folder
for b in "${BASINS[@]}"; do
  d="$(dirname "$(dirname "$b")")"
  forkairos fetch wrf_saag --basin "$b" --start "$START" --end "$END" --work-dir "$d/trabajo" \
      --humidity clip --workers 4
done
