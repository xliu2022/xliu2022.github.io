#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
base=../../global/degree
d=$(mktemp -d "${TMPDIR:-/tmp}/f44-cut.XXXXXXXX")
trap 'rm -f "$d"/check "$d"/scores "$d"/in.txt; rmdir "$d"' EXIT
"${CXX:-g++}" -O3 -fopenmp -std=c++17 -march=native "$base/check.cpp" -o "$d/check"
gzip -dc "$1" > "$d/in.txt"
shift
"$d/check" "$d/in.txt" "$base/hosts.g6" 18521 > "$d/scores"
python3 -B verify.py "$base/hosts.g6" "$d/scores" "$@"
