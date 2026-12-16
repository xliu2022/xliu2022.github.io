#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
workers="${1:-4}"
python3 verify.py --threads "$workers"
python3 audit.py "$workers"
python3 scalar.py
python3 finite.py
echo 'F66 exact replay passed.'
