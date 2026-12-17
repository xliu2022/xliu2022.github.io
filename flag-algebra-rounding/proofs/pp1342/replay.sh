#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${1:-4} RES_JOBS=${RES_JOBS:-${1:-4}}
case "$OMP_NUM_THREADS" in ''|*[!0-9]*|0) echo 'Use a positive thread count.' >&2; exit 2;; esac
out=$(mktemp -d)
trap 'rm -f "$out"/check; rmdir "$out"' EXIT
check_cpp() {
    "${CXX:-g++}" -O3 -std=c++17 -fopenmp -fsanitize=undefined -fsanitize-undefined-trap-on-error -fno-sanitize-recover=all "$1.cpp" -o "$out/check"
    "$out/check"
}
(
  cd structure
  python3 lib/affine.py lib/results/mid.npz .19883696930806
  python3 lib/check_flags.py lib/results/mid.npz .19883696930806 1
  python3 lib/affine.py lib/results/near.npz .198836959771 .19883696930806
  python3 lib/check_flags.py lib/results/near.npz .198836959771 .19883696930806
  python3 cap.py
  python3 bounds.py
  python3 certify.py s3 a
  python3 certify.py s3 b
  check_cpp lib/simplex
  check_cpp lib/simplex_alt
  python3 lib/seven.py
)
(
  cd rigidity
  python3 end.py
  check_cpp bounds
  check_cpp independent
  check_cpp first_gap
  python3 first_gap.py
  check_cpp second
  check_cpp right_alt
  python3 counts.py
  python3 residual.py
)
check_cpp global
check_cpp independent
python3 identities.py
"${FLINT_PYTHON:-python3}" algebra.py
echo 'PASS 1342 packing density and stability'
