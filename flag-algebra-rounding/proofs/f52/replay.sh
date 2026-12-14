#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS="${1:-4}"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/output.json" "$tmp/count"; rmdir "$tmp"' EXIT
python3 verify.py --save "$tmp/output.json"
cmp verified.json "$tmp/output.json"
g++ -O3 -std=c++17 -fopenmp count.cpp -o "$tmp/count"
"$tmp/count"
