#!/usr/bin/env bash
# Verify the partition certificate and the three local estimates for the directed P5.
set -euo pipefail
cd "$(dirname "$0")"
: "${CXX:=c++}" "${PYTHON:=python3}"
where=$(mktemp -d "${TMPDIR:-/tmp}/or5-proof.XXXXXXXX")
trap 'rm -f "$where/marker" "$where/star"; rmdir "$where"' EXIT
"$PYTHON" -B -c 'import sys; sys.exit(0 if __debug__ else "Enable Python assertions")'

echo "1/4. Partition from a directed four-vertex path"
if [[ -z "${GMP_PREFIX:-}" ]] && printf '#include <boost/multiprecision/cpp_int.hpp>\n' |
    "$CXX" -std=c++17 -E -x c++ - >/dev/null 2>&1; then
    "$CXX" -O3 -std=c++17 check/marker.cpp -o "$where/marker"
else
    if [[ -z "${GMP_PREFIX:-}" && -r /opt/homebrew/include/gmpxx.h ]]; then
        GMP_PREFIX=/opt/homebrew
    fi
    flags=(-DOR5_USE_GMP)
    if [[ -n "${GMP_PREFIX:-}" ]]; then
        flags+=(-isystem "$GMP_PREFIX/include" -L"$GMP_PREFIX/lib")
    fi
    "$CXX" -O3 -std=c++17 "${flags[@]}" check/marker.cpp -lgmpxx -lgmp -o "$where/marker"
fi
"$where/marker" < data/direct.txt
echo "2/4. Reassigning one vertex"
"$CXX" -O3 -std=c++17 -ftrapv check/star.cpp -o "$where/star"
"$where/star"
echo "3/4. An incorrect pair and two errors sharing a vertex"
"$PYTHON" -B check/adjacent.py
echo "4/4. Rational bounds for the final comparison"
"$PYTHON" -B check/calculus.py
echo "PASS. All four exact checks completed."
