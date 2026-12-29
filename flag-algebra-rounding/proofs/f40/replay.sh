#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
cxx=${CXX:-g++}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/f40-check.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
if ! python3 -B -c 'import sys; sys.exit(not __debug__)'; then
    echo "Enable Python assertions." >&2
    exit 1
fi
# The catalogue and the certificate are read once per verifier.
flags=(-std=c++17 -O3 -fopenmp ${CPPFLAGS:-} ${CXXFLAGS:-})
"$cxx" "${flags[@]}" -ftrapv prove.cpp -o "$tmp/weights"
"$tmp/weights"
python3 -B local.py
python3 -B root.py
for name in check audit; do
    "$cxx" "${flags[@]}" "$name.cpp" -o "$tmp/$name" ${LDFLAGS:-} -lgmp
done
gzip -dc close40.gz > "$tmp/gram"
# The same target, first as a bit mask and then as a list of edges.
"$tmp/check" "$tmp/gram" hosts.g6 17491 > "$tmp/check.out"
tail -3 "$tmp/check.out"
"$tmp/audit" "$tmp/gram" hosts.g6 010204051345 > "$tmp/audit.out"
python3 -B bridge.py "$tmp"
echo 'F40 integer checks passed.'
