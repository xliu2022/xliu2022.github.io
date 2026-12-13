#!/usr/bin/env bash
set -euo pipefail
pkg=$(cd -- "$(dirname -- "$0")" && pwd)
work=${1:-$(mktemp -d)}
mkdir -p "$work"/{path,bin}
work=$(cd -- "$work" && pwd)
sage_bin=${SAGE_BIN:-sage}
nauty_inc=${NAUTY_INCLUDE:-$("$sage_bin" -python -c 'from sage.env import SAGE_LOCAL; print(SAGE_LOCAL+"/include")')}
nauty_lib=${NAUTY_LIB:-$("$sage_bin" -python -c 'from sage.env import SAGE_LOCAL; print(SAGE_LOCAL+"/lib/libnauty.a")')}
compiler=${CXX:-g++}
threads=${OR14_THREADS:-16}
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
for src in path_recount; do
    "$compiler" -O3 -std=c++17 -fopenmp "$pkg/$src.cpp" -o "$work/bin/$src"
done
for src in path_counts; do
    "$compiler" -O3 -std=c++17 -fopenmp -I"$nauty_inc" "$pkg/$src.cpp" "$nauty_lib" -o "$work/bin/$src"
done
OMP_NUM_THREADS="$threads" "$work/bin/path_counts" 7 8 "$work/path"
OMP_NUM_THREADS="$threads" "$work/bin/path_recount" "$work/path"
OMP_NUM_THREADS=1 "$sage_bin" -python "$pkg/path_certificate.py" "$work/path" "$pkg/p7-certificate.json.gz"
python3 "$pkg/path_extensions.py"
