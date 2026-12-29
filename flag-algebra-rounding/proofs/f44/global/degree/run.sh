#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
d=$(mktemp -d "${TMPDIR:-/tmp}/degree.XXXXXXXX")
trap 'rm -f "$d"/score "$d"/factor.txt "$d"/score.txt; rmdir "$d"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -fopenmp -march=native check.cpp -o "$d/score"
gzip -cd factor.gz > "$d/factor.txt"
OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} "$d/score" "$d/factor.txt" hosts.g6 18521 > "$d/score.txt"
python3 -B check.py "$d/score.txt"
