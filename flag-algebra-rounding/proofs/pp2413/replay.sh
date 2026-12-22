#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
case "${1:-all}" in
  all) steps=(base structure tail first contact) ;;
  --local) steps=(contact) ;;
  base|structure|tail|first|contact) steps=("$1") ;;
  *) echo "Usage: bash replay.sh [base|structure|tail|first|contact|--local]" >&2; exit 2 ;;
esac
for step in "${steps[@]}"; do
  echo "Checking $step"
  bash "$step/replay.sh"
done
echo "PASS requested 2413 checks"
