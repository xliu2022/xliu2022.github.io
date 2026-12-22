#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
jobs=()
names=()
runcheck() {
    local name=$1
    shift
    names+=("$name")
    "$@" > "$tmp/$name" 2>&1 &
    jobs+=("$!")
}
gridcheck() {
    local exe=$1
    g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "verify/$exe.cpp" -o "$tmp/$exe.exe" || return 1
    "$tmp/$exe.exe" < "../tail/results/axis.txt" > "$tmp/$exe.log" || return 1
    cmp "results/$exe.expected" "$tmp/$exe.log" || return 1
    head -1 "$tmp/$exe.log"
}
newaxis() {
    python3 verify/axis.py > "$tmp/axis.txt" || return 1
    cmp results/axis.txt "$tmp/axis.txt" || return 1
    cat "$tmp/axis.txt"
}
runcheck axis newaxis
runcheck recount python3 verify/recount.py
runcheck first python3 verify/first.py
runcheck clip python3 verify/clip.py
runcheck projection python3 verify/project.py
runcheck tail python3 verify/tail.py
runcheck shared gridcheck shared
runcheck front gridcheck front
runcheck final gridcheck final
fail=0
for i in "${!jobs[@]}";do
    if ! wait "${jobs[$i]}";then fail=1;fi
    echo "[${names[$i]}]"
    cat "$tmp/${names[$i]}"
done
if ((fail));then echo 'FAILED';exit 1;fi
echo 'PASS all first-component computations'
