#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-12}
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
runcheck scalars python3 verify/scalars.py
runcheck cuts python3 verify/cuts.py
runcheck example python3 verify/obstruction.py
runcheck profiles python3 verify/profiles.py "../base/cert/profile.txt"
runcheck joint python3 verify/tie.py results/tie.npz
runcheck center python3 verify/root.py results/center28.npz center .28
runcheck corner python3 verify/root.py results/corner18.npz corner .18
runcheck diagonal python3 verify/root.py results/diag000.npz diag0 0
runcheck wedge python3 verify/root.py results/wedge28.npz wedge .28
runcheck center2 python3 verify/recount.py results/center28.npz center .28
runcheck corner2 python3 verify/recount.py results/corner18.npz corner .18
runcheck diagonal2 python3 verify/recount.py results/diag000.npz diag0 0
runcheck wedge2 python3 verify/recount.py results/wedge28.npz wedge .28
runcheck up python3 verify/root.py results/locupper.npz upper .016995
runcheck up2 python3 verify/recount.py results/locupper.npz upper .016995
for b in .44 -.44;do
  runcheck b$b python3 verify/root.py results/br$b.npz lower "$b"
  runcheck b2$b python3 verify/recount.py results/br$b.npz lower "$b"
done
for c in closure boxes hessian;do
    g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all verify/$c.cpp -o "$tmp/$c-run"
    runcheck "$c" "$tmp/$c-run"
done
fail=0
for i in "${!jobs[@]}"; do
    if ! wait "${jobs[$i]}"; then fail=1; fi
    printf '\n[%s]\n' "${names[$i]}"
    cat "$tmp/${names[$i]}"
done
if [ "$fail" -ne 0 ]; then echo 'FAILED'; exit 1; fi
echo 'PASS all exact checks'
