#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export CXX="${CXX:-g++}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
py="${PY:-python3}"
"$py" -B -c 'import sys; sys.exit(0 if __debug__ else "Enable Python assertions")'
work=$(mktemp -d "${TMPDIR:-/tmp}/directed-p6.XXXXXXXX")
trap 'rm -f "$work/check" "$work/single" "$work/score"; rmdir "$work"' EXIT
"$CXX" -O3 -fopenmp -std=c++17 check.cpp -o "$work/check"
gzip -dc certificate.txt.gz | "$work/check" | tee "$work/score"
grep -Fxq 'SCORE 5712169516684676880003016416000 133331673066660192535109959680000' "$work/score"
"$CXX" -O3 -fopenmp -std=c++17 single.cpp -o "$work/single"
"$work/single"
for file in three contacts finish; do "$py" -I "$file.py"; done
echo 'PASS unrestricted directed P6, 120/2801'
