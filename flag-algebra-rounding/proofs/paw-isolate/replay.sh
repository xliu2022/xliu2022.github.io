#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${1:-4} OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -f "$tmp/saved" "$tmp/main" "$tmp/other"; rmdir "$tmp"' EXIT
gzip -cd slacks.txt.gz > "$tmp/saved"
python3 verify.py --workers "$OMP_NUM_THREADS" --slacks "$tmp/main"
cmp "$tmp/main" "$tmp/saved"
python3 alternate/check.py --workers "$OMP_NUM_THREADS" --slacks "$tmp/other"
cmp "$tmp/other" "$tmp/saved"
python3 structure.py
python3 pairs.py
echo "Both exact slack tables and the structural checks passed."
