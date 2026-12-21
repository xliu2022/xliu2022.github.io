#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
case "${1:-all}" in
  all) cases=(cycles-long cycle-6 cycle-7 minus-7 minus-long) ;;
  cycles-long|cycle-6|cycle-7|minus-7|minus-long) cases=("$1") ;;
  *) echo "Usage: bash check.sh [all|cycles-long|cycle-6|cycle-7|minus-7|minus-long]" >&2; exit 2 ;;
esac
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
export OMP_STACKSIZE=${OMP_STACKSIZE:-16M}
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
py=${PYTHON:-python3}
cxx=${CXX:-g++}
flags=(-std=c++17 -O3 -fopenmp -I"$root/common")
if [[ $(uname -m) == x86_64 ]]; then flags+=(-march=native); fi
if [[ -n ${CXXFLAGS:-} ]]; then
    read -r -a user_flags <<< "$CXXFLAGS"
    flags+=("${user_flags[@]}")
fi
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
mkdir cycle-6 cycle-7 minus-7 minus-long cycles-long
compile() {
    "$cxx" "${flags[@]}" "$root/$1.cpp" -o "$work/$1"
}
check_hashes() {
    if command -v sha256sum >/dev/null; then sha256sum -c -; else shasum -a 256 -c -; fi
}
if [[ ${cases[*]} == *minus* ]]; then
    "$py" -B -c 'import sys, numpy; assert sys.version_info >= (3,10) and __debug__'
fi
mkdir common
if [[ ${cases[*]} != cycles-long ]]; then
    compile common/hosts
    ./common/hosts
    grep '/hosts.csv$' "$root/common/generated.sha256" | check_hashes
fi
if [[ ${cases[*]} == *cycle-* ]]; then
    compile common/coverage
    compile common/regroup
fi
for part in "${cases[@]}"; do
    echo "Checking $part"
    (
        cd "$work/$part"
        case "$part" in
        cycles-long)
            compile cycles-long/verify
            ./verify "$root/$part/squares.txt"
            ./verify "$root/$part/squares.txt" --all
            ;;
        cycle-6)
            compile cycle-6/audit6
            ../common/coverage 6
            ../common/regroup 6 "$root/$part/proof.dat" 500000000 byroots
            ./audit6 "$root/$part/proof.dat" byperm
            cmp byroots byperm
            echo "All seven-vertex scores agree."
            ;;
        cycle-7)
            for name in audit verify8 recheck8; do compile "$part/$name"; done
            ../common/coverage 7
            ../common/regroup 7 "$root/$part/proof.dat" 525000000 byroots
            ./verify8 byroots 515235000
            ./recheck8 byroots 515235000
            ./audit 7 "$root/$part/proof.dat" 525000000 byperm
            cmp byroots byperm
            echo "All seven-vertex scores agree."
            ;;
        minus-7|minus-long)
            cp "$root/$part/"*.dat "$root/$part/"*.py "$root/$part/boxes.json" .
            for name in coverage audit project; do compile "$part/$name"; done
            ./coverage
            if [[ $part == minus-7 ]]; then
                compile "$part/regroup"
                compile "$part/pairs44"
                for cert in ordinary.dat cut.dat; do
                    ./audit "$cert"
                    ./regroup "$cert"
                done
                ./pairs44
            else
                compile "$part/fourfour"
                ./audit degree.dat -1
                ./audit cut.dat 1
                ./fourfour
            fi
            ./project
            (cd "$work" && grep "  $part/maxima.txt$" "$root/common/generated.sha256" | check_hashes)
            "$py" -B verify.py boxes.json
            "$py" -B crosscheck.py
            ;;
        esac
    )
done
echo "All requested checks passed."
