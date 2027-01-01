#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export CXX="${CXX:-g++}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
py="${PY:-python3}"
"$py" -B -c 'import sys; sys.exit(0 if __debug__ else "Enable Python assertions")'
"$py" -B -c 'import numpy, scipy, sympy'
work=$(mktemp -d "${TMPDIR:-/tmp}/f35.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
mkdir "$work/general" "$work/cert2" "$work/km0"
flags=(-std=c++17 -O3 -fopenmp)
check_overflow=(-fsanitize=signed-integer-overflow -fsanitize-undefined-trap-on-error)
echo '1/4. Excluding triangles in an extremal weighted graph'
for f in general/cert/*.dat.gz; do
   gzip -dc "$f" > "$work/general/$(basename "$f" .gz)"
done
"$CXX" "${flags[@]}" "${check_overflow[@]}" general/cover.cpp -o "$work/cover"
"$work/cover" "$work/general"
echo '2/4. Reducing triangle-free graphs to the bipartite problem'
"$py" -B bip/cross/triangle/verify35.py
echo '3/4. Finding four groups on each side'
for name in angle4.txt tabs4.txt angle5b.txt tables35; do
    gzip -dc "bip/seed/inputs/$name.gz" > "$work/$name"
done
"$CXX" "${flags[@]}" bip/seed/check/rect5.cpp -o "$work/rect5"
"$py" -B bip/seed/check/rect4.py "$work/angle4.txt" "$work/tabs4.txt"
"$work/rect5" "$work/angle5b.txt" "$work/tables35" > "$work/sums"
"$py" -B bip/seed/check/poly.py "$work/sums" "$work/angle5b.txt"
"$py" -B bip/seed/check/ratios.py
"$py" -B bip/seed/check/constants.py
echo '4/4. Missing pairs and optimization within the four groups'
for name in cert2/g4 cert2/g5 km0/g5 root.tbl; do
   gzip -dc "bip/cross/inputs/${name//\//-}.gz" > "$work/$name"
done
cp bip/cross/inputs/settings.json "$work/cert2/"
"$CXX" "${flags[@]}" "${check_overflow[@]}" bip/cross/verify/matrix.cpp -o "$work/matrix"
"$work/matrix" 4 "$work/cert2/g4" "$work/root.tbl" > "$work/cert2/a"
"$work/matrix" 5 "$work/cert2/g5" "$work/tables35" > "$work/cert2/b"
"$py" -B bip/cross/verify/finish.py "$work/cert2"
"$work/matrix" 5 "$work/km0/g5" "$work/tables35" > "$work/km0/b"
"$py" -B bip/cross/verify/trace.py "$work/km0"
for code in defects loss boxprove; do "$py" -B "bip/cross/verify/$code.py"; done
for code in arithmetic peak curve grad; do "$py" -B "bip/kernel/$code.py"; done
echo 'PASS F35 global value, triangle exclusion and bipartite optimization'
