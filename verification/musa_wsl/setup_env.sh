#!/bin/bash
# Isolated MuSA/FSM2 check environment in WSL: new conda prefix and a copy of MuSA.
# Touches nothing else (no other environment, no system packages, no change to SPTC).
set -eu
ROOT="$HOME/forkairos-check"
mkdir -p "$ROOT"
if [ ! -x "$ROOT/env/bin/python" ]; then
  ~/miniconda3/bin/conda create -y -q -p "$ROOT/env" -c conda-forge --override-channels \
    python=3.12 numpy pandas scipy scikit-learn statsmodels numba netcdf4 python-blosc threadpoolctl \
    "libblas=*=*openblas" pip
  "$ROOT/env/bin/pip" install -q --no-deps pandas-downcast
fi
SRC="${1:?usage: setup_env.sh /mnt/c/.../SPTC/external/MuSA}"   # read only
rm -rf "$ROOT/MuSA"
mkdir -p "$ROOT/MuSA"
( cd "$SRC" && tar --exclude=./__pycache__ --exclude=./MuSA.egg-info --exclude=./DATA -cf - . ) | ( cd "$ROOT/MuSA" && tar -xf - )
git -C "$SRC" rev-parse HEAD > "$ROOT/MuSA/COMMIT" 2>/dev/null || true
"$ROOT/env/bin/python" -c "import numpy, pandas, scipy, sklearn, statsmodels, numba, netCDF4, blosc, threadpoolctl, pdcast; print('python ok', numpy.__version__, netCDF4.__version__)"
gfortran --version | head -1
ls "$ROOT/MuSA"
