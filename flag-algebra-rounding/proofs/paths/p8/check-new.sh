#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-36}
python3 -B check/identities.py
python3 -B check/words.py
python3 -B check/seed.py
python3 -B check/project.py
python3 -B flags/verify.py
echo 'PASS new P8 checks'
