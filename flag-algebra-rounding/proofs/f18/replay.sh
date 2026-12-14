#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS="${1:-4}"
python3 templates.py
python3 pairs.py
python3 -u verify.py --threads "$OMP_NUM_THREADS"
python3 repeat.py
