#!/bin/bash
#SBATCH -J FK_Aceptacion
#SBATCH -p main
#SBATCH -n 44
#SBATCH --ntasks-per-node=44
#SBATCH --mem-per-cpu=1000
#SBATCH -t 01:00:00
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

# Prueba de aceptación de forkairos con CHM 1.5.4 (verification/chm/PROCEDURE.md).
# Corre un caso en su propia carpeta, en un directorio independiente de SnowDA7. De SnowDA7 solo
# se enlaza la malla (lectura); no se escribe nada allí.
#
# Uso, desde el directorio de la prueba (p. ej. ~/forkairos_aceptacion):
#   mkdir -p logs && sbatch aceptacion.sh CASO      # CASO/CASO.json ya armado con armar_json_fk.py

set -euo pipefail
CASO="${1:?Falta el caso}"
ROOT="$(pwd)"
MESH_DIR="${MESH_DIR:-${HOME}/SnowDA7/data/mesh}"
d="${ROOT}/${CASO}"
[[ -f "${d}/${CASO}.json" ]] || { echo "[ERROR] Falta ${d}/${CASO}.json"; exit 1; }
[[ -e "${d}/${CASO}.nc" ]] && { echo "[ERROR] Ya existe la salida ${d}/${CASO}.nc"; exit 1; }

malla=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["meshes"]["mesh"])' "${d}/${CASO}.json")
[[ -f "${MESH_DIR}/${malla}" && -d "${MESH_DIR}/${malla}.meshes" ]] || { echo "[ERROR] No está la malla ${malla}"; exit 9; }
ln -sfn "${MESH_DIR}/${malla}" "${d}/${malla}"
ln -sfn "${MESH_DIR}/${malla}.meshes" "${d}/${malla}.meshes"

module purge
module load gcc/14.2.0-nlhpc openmpi/5.0.8-zen4-o chm/1.5.4-mpi-zen4-j
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
echo "[INFO] $(module -t list 2>&1 | tr '\n' ' ')"
t0=$(date +%s)
( cd "$d" && srun CHM -f "${CASO}.json" 1> chm.out 2> chm.err )
echo "[OK] ${CASO}: $(( $(date +%s) - t0 )) s"
