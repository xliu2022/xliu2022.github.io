#!/usr/bin/env bash
# Verify the five claims with exact integers and fractions, without an SDP solver.
set -euo pipefail
cd "$(dirname "$0")"
: "${CXX:=c++}"
: "${PYTHON:=python3}"
where=$(mktemp -d "${TMPDIR:-/tmp}/or4-proof.XXXXXXXX")
trap 'rm -f "$where/seed" "$where/far"; rmdir "$where"' EXIT

echo "1/5. Full order-six density certificate"
if [[ -z "${GMP_PREFIX:-}" ]] && printf '#include <boost/multiprecision/cpp_int.hpp>\n' |
    "$CXX" -std=c++17 -E -x c++ - >/dev/null 2>&1; then
    "$CXX" -O3 -std=c++17 check/seed.cpp -o "$where/seed"
else
    if [[ -z "${GMP_PREFIX:-}" && -r /opt/homebrew/include/gmpxx.h ]]; then
        GMP_PREFIX=/opt/homebrew
    fi
    flags=(-DOR4_USE_GMP)
    if [[ -n "${GMP_PREFIX:-}" ]]; then
        flags+=(-isystem "$GMP_PREFIX/include" -L"$GMP_PREFIX/lib")
    fi
    "$CXX" -O3 -std=c++17 "${flags[@]}" check/seed.cpp -lgmpxx -lgmp -o "$where/seed"
fi
"$where/seed" < data/full2-gram.txt
echo "2/5. Local cost certificate"
"$where/seed" local < data/a3-local.txt
echo "3/5. Distant vertex certificate"
"$CXX" -O3 -std=c++17 -ftrapv check/far.cpp -o "$where/far"
"$where/far" < data/far.tree
echo "4/5. Near vertex coefficient bounds"
"$PYTHON" -B check/near.py
echo "5/5. Point pairs, path orientation and constants"
"$PYTHON" -B check/logic.py
echo "PASS. All five exact checks completed."
