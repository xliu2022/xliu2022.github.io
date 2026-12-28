#!/bin/bash
# Usage: bash replay.sh 8    (PYTHON=/path/to/python3 is optional)
set -euo pipefail
cd -- "$(dirname -- "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
export PYTHONDONTWRITEBYTECODE=1
exec "${PYTHON:-python3}" -B -u replay.py "$@"
