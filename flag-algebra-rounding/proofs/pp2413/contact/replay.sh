#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
check_cpp() {
  local file=$1
  g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all "verify/$file.cpp" -o "$tmp/$file" && "$tmp/$file"
}
pids=()
tags=()
start_check() {
  local label=$1
  shift
  tags+=("$label")
  "$@" > "$tmp/$label.log" 2>&1 &
  pids+=("$!")
}
for f in debt clipped remainder plain;do start_check "$f" check_cpp "$f";done
for f in geometry hand audit audit_budget audit_debt;do start_check "$f" python3 "verify/$f.py";done
fail=0
for i in "${!pids[@]}";do
  if ! wait "${pids[$i]}";then fail=1;fi
  echo "[${tags[$i]}]"
  cat "$tmp/${tags[$i]}.log"
done
if ((fail));then echo 'FAILED';exit 1;fi
echo 'PASS contact estimates and endpoint exclusion'
