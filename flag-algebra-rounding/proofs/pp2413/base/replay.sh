#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
python3 -c 'import numpy,sys; assert __debug__; print("Python",sys.version.split()[0],"NumPy",numpy.__version__)'
names=()
jobs=()
runcheck() {
    local name=$1
    shift
    names+=("$name")
    "$@" > "$tmp/$name" 2>&1 &
    jobs+=("$!")
}
runcheck lower python3 verify/lower.py
runcheck cross python3 verify/cross.py
runcheck band python3 verify/band.py
runcheck constants python3 verify/constants.py
runcheck formula python3 verify/formula.py
runcheck support python3 verify/support.py
runcheck seven python3 verify/u7.py results/alt.npz .10476925
runcheck eight python3 verify/mix.py results/alt.npz results/eight.npz 1/50000 .104769
runcheck double python3 verify/second8.py results/alt.npz results/eight.npz 1/50000 79268994342454929642914406071/756607349509620110632960393216
for pair in 5x=.000045586 5y=.000048357 5b=.000064596 6b=.000099773 5b+6b=.000130894 7a=.000972990; do
    key=$(echo "$pair"|cut -d= -f1)
    threshold=$(echo "$pair"|cut -d= -f2)
    runcheck "$key" python3 verify/penalty.py "results/$key.npz" "$key" "$threshold"
done
g++ -std=c++17 -O3 -fopenmp verify/support.cpp -o "$tmp/support-binary"
runcheck support2 env OMP_NUM_THREADS="${OMP_NUM_THREADS:-10}" "$tmp/support-binary"
fail=0
for i in "${!jobs[@]}"; do
    if ! wait "${jobs[$i]}"; then fail=1; fi
    printf '\n[%s]\n' "${names[$i]}"
    cat "$tmp/${names[$i]}"
done
if [ "$fail" -ne 0 ]; then echo 'FAILED'; exit 1; fi
echo 'PASS all finite checks'
