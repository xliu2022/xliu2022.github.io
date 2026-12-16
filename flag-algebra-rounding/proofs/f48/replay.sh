#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmpdir=$(mktemp -d)
trap 'rm -f "$tmpdir/root"; rmdir "$tmpdir"' EXIT
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=${1:-24}
python3 verify_seed.py "$OMP_NUM_THREADS"
python3 audit.py "$OMP_NUM_THREADS"
g++ -O3 -fopenmp -std=c++17 root.cpp -o "$tmpdir/root"
"$tmpdir/root"
python3 check_boxes.py
python3 finite.py
python3 audit_finite.py
