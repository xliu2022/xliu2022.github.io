#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
if [[ -n "${PYTHONOPTIMIZE:-}" ]]; then echo "Please unset PYTHONOPTIMIZE." >&2; exit 1; fi
python3 -B -c 'import numpy, scipy'
python3 -B ../paths/p5/verify.py
(
 cd global
 bash degree/run.sh
 python3 -B match.py
 python3 -B pairgap.py
 python3 -B pair_direct.py
 (cd weights; python3 -B constants.py; python3 -B roles.py; python3 -B check_weights.py; python3 -B check.py)
 (cd rows; python3 -B check.py)
 (cd original-cut; python3 -B check.py)
 (cd cut; python3 -B verify.py)
)
python3 -B stationary/struct/verify.py
(
 cd disconnect
 python3 -B further.py
 python3 -B weighted.py
 bash seed/audit.sh short4.gz .818 .857 .0006 .15
 bash seed/audit.sh mref6.gz .809 .853 .00115 .113
 (cd cut; python3 -B verify.py)
 (cd cut2; python3 -B verify.py)
 (cd interior; python3 -B check.py)
)
python3 -B weighted/local/check_local.py
bash pentagon/replay.sh
echo "F44 finite checks passed"
