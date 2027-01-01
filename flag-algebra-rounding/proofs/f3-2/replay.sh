#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export CXX="${CXX:-g++}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
py="${PY:-python3}"
"$py" -B -c 'import sys; sys.exit(0 if __debug__ else "Enable Python assertions")'
work=$(mktemp -d "${TMPDIR:-/tmp}/f3-2.XXXXXXXX")
trap 'rm -f "$work/verify" "$work/log"; rmdir "$work"' EXIT
"$py" -I localcheck.py
"$CXX" -std=c++17 -O3 -fopenmp verify.cpp -o "$work/verify"
"$work/verify" factors.txt | tee "$work/log"
grep -F 'maximum 1760584015557943753680 / 5040000000000000000000' "$work/log" >/dev/null
echo 'PASS F3,2 partition and local checks'
