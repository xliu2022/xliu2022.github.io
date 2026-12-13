#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
sha256sum -c SHA256SUMS
check_dir=$(mktemp -d)
trap 'rm -r -- "$check_dir"' EXIT
python3 -B check_algebra.py > "$check_dir/algebra.json"
cmp algebra.json "$check_dir/algebra.json"
opts=()
if [[ -n ${OR22_WORKERS:-} ]]; then
    opts+=(--workers "$OR22_WORKERS")
fi
python3 -B enumerate.py "${opts[@]}" > "$check_dir/enumeration.json"
cmp enumeration.json "$check_dir/enumeration.json"
echo "Enumeration, coefficient and projection checks passed."
