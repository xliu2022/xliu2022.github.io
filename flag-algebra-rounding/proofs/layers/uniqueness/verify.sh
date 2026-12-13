#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
sha256sum -c SHA256SUMS
check_dir=$(mktemp -d)
trap 'rm -r -- "$check_dir"' EXIT
python3 -B check_shape.py > "$check_dir/shape.json"
cmp shape.json "$check_dir/shape.json"
python3 -B propose.py > "$check_dir/candidates.json"
cmp candidates.json "$check_dir/candidates.json"
python3 -B check_layers.py > "$check_dir/layers.json"
cmp layers.json "$check_dir/layers.json"
python3 - <<'PY'
from fractions import Fraction
import json
from pathlib import Path

layers = json.loads(Path("layers.json").read_text())
lo, hi = map(Fraction, layers["density"])
if hi-lo != Fraction(1,10**32):
    raise ValueError("incorrect width of the density enclosure")
print("Layer widths and density enclosure verified.")
PY
