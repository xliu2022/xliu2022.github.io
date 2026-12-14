#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS="${1:-4}"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/output.json"; rmdir "$tmp"' EXIT
check_report() {
    local report=$1
    shift
    python3 -u "$@" --save "$tmp/output.json"
    cmp "$report" "$tmp/output.json"
}
check_report verified.json certificates.py --threads "$OMP_NUM_THREADS"
check_report butterfly-verified.json butterfly.py
check_report global-verified.json global_repair.py
check_report independent-verified.json independent.py
check_report fine-verified.json global_repair.py --fine
