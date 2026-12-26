#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-36}
bash local/replay.sh
bash check-new.sh
echo 'PASS all checks in P8-joint'
