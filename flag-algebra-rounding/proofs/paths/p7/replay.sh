#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
: "${OMP_NUM_THREADS:=24}"
export OMP_NUM_THREADS
run_flags() {
  python3 -u flags/verify.py
}
run_path() {
  python3 check/words.py
  python3 check/identities.py
  python3 check/extensions.py
  python3 local/audit.py
  python3 local/forest.py
  python3 local/envelope.py
  python3 local/stars.py
  python3 local/gate.py
  python3 local/bridge.py
}
run_cycle() {
  python3 check/project.py
}
run_second() {
  "${RATIONAL_PYTHON:-python3}" check/rational.py
}
if [[ "${1:-}" == --parallel ]]; then
  mkdir -p logs
  run_flags >logs/flags.txt 2>&1 & f=$!
  run_path >logs/path.txt 2>&1 & p=$!
  run_cycle >logs/cycle.txt 2>&1 & c=$!
  run_second >logs/rational.txt 2>&1 & r=$!
  status=0
  for job in "$f" "$p" "$c" "$r"; do
    wait "$job" || status=1
  done
  cat logs/{flags,path,cycle,rational}.txt
  if ((status)); then exit "$status"; fi
else
  run_flags
  run_path
  run_cycle
  run_second
fi
echo 'PASS P7 finite checks'
