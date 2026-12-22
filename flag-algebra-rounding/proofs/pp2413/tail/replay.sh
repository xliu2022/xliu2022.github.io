#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
python3 -c 'import numpy,sys; assert __debug__;print("Python",sys.version.split()[0],"NumPy",numpy.__version__)'
jobs=()
names=()
runcheck() {
    local name=$1
    shift
    names+=("$name")
    "$@" > "$tmp/$name" 2>&1 &
    jobs+=("$!")
}
runcheck energy python3 verify/energy.py
runcheck front python3 verify/front.py
runcheck candidate python3 verify/grid.py
runcheck recount python3 verify/recount.py
gridcheck() {
    python3 verify/axis.py > "$tmp/axis.txt" || return 1
    cmp results/axis.txt "$tmp/axis.txt" || return 1
    echo 'PASS all six-point coefficients and 74 dual bounds'
    g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all verify/localize.cpp -o "$tmp/gridcheck" || return 1
    "$tmp/gridcheck" < "$tmp/axis.txt" > "$tmp/grid.log" || return 1
    cmp results/grid.expected "$tmp/grid.log" || return 1
    cat "$tmp/grid.log"
}
runcheck localize gridcheck
fail=0
for i in "${!jobs[@]}";do
    if ! wait "${jobs[$i]}";then fail=1;fi
    echo "[${names[$i]}]"
    cat "$tmp/${names[$i]}"
done
if ((fail));then echo 'FAILED';exit 1;fi
echo 'PASS new integer checks'
