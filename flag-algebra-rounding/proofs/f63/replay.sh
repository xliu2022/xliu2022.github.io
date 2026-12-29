#!/usr/bin/env bash
# Run from any working directory. Pass --scalar for independent integer Gram checks.
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != "--scalar" ) ]]; then
  echo "Usage: bash replay.sh [--scalar]" >&2
  exit 2
fi
if [[ -n "${PYTHONOPTIMIZE:-}" ]]; then
  echo "Unset PYTHONOPTIMIZE before verification." >&2
  exit 1
fi
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OMP_STACKSIZE=${OMP_STACKSIZE:-64M}
export CXX=${CXX:-g++} PER_JOB=${PER_JOB:-$OMP_NUM_THREADS}
export TMPDIR=${TMPDIR:-/tmp}
test -w "$TMPDIR"
python3 -B -c 'import sys,numpy,sympy,scipy; assert sys.maxsize>2**32 and sys.version_info>=(3,10) and __debug__'
stack=$(ulimit -Hs)
if [[ "$stack" == unlimited || "$stack" -ge 131072 ]]; then
  ulimit -Ss 131072
else
  ulimit -Ss "$stack"
fi
work=$(mktemp -d "$TMPDIR/f63.XXXXXXXX")
trap 'rm -f "$work/prove" "$work/chambers" "$work/direct"; rmdir "$work"' EXIT
run_cpp() {
  "$CXX" -O3 -std=c++17 -fopenmp -ftrapv "$1" -o "$work/$2"
  "$work/$2"
}
echo 'Template weights and induced copies'
python3 -B defect/exact.py
run_cpp five/old/prove.cpp prove
python3 -B five/old/root.py
echo 'Initial upper bound and relative degrees'
python3 -B five/eight/replay.py
python3 -B five/cuts/verify.py
python3 -B five/cuts/orders.py
echo 'Density restrictions'
python3 -B branch/marg/audit.py
python3 -B branch/marg/check.py
python3 -B branch/check.py
python3 -B branch/stats/check7.py
python3 -B joint/poly/collect.py
python3 -B joint/verify7.py
python3 -B joint/verify8.py "$@"
python3 -B joint/conclude.py
python3 -B joint/joint.py
echo 'Local estimate and assignment to the grid'
run_cpp six/repair/chambers.cpp chambers
python3 -B joint/localgap.py
run_cpp branch/local/direct.cpp direct
python3 -B branch/local/verify.py
echo 'Independent counts, 48 seven-vertex and 8 eight-vertex certificates, and all signs'
python3 -B joint/station/verify.py
python3 -B defect/seed/cross7.py
python3 -B defect/audit7.py
python3 -B defect/audit8.py "$@"
python3 -B defect/close.py
echo 'F63 finite checks passed'
