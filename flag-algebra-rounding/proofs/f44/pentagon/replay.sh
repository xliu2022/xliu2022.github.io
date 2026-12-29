#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-12}
python=${PYTHON_BIN:-python3}
"$python" -B scalar.py
"$python" -B analytic/verify.py
"$python" -B analytic/orders.py
"$python" -B seven/verify.py
"$python" -B seven/cross.py
bash gate/replay.sh
echo 'F44 PENTAGON AND REPAIR FINITE CHECKS PASS'
