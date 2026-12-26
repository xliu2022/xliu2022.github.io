#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE PYTHONDONTWRITEBYTECODE=1
python3 -B verify.py
for c in forest envelope stars audit gate; do
    echo "$c"
    python3 -B "$c.py"
done
echo 'PASS local path and switch checks'
