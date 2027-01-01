#!/usr/bin/env bash
# Check the full seven-vertex bound. Add --both for a separate orbit census.
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || ( $# -eq 1 && $1 != --both ) ]]; then
    echo "Usage: bash verify.sh [--both]" >&2
    exit 2
fi
out=$(mktemp -d "${TMPDIR:-/tmp}/four-of-five.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
compile() {
    "${CXX:-g++}" -std=c++17 -O3 -fopenmp -ftrapv "$1.cpp" -o "$out/$1"
}
python3 -B validate.py
compile exact
"$out/exact" < all.cert
if [[ ${1:-} == --both ]]; then
    compile hosts
    compile independent
    "$out/hosts" "$out/representatives"
    "$out/independent" "$out/representatives" < all.cert
fi
