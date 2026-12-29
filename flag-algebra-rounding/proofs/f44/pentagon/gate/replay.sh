#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -B fast.py 135 140 | cmp - values.projected
python3 -B pair_cert.py
python3 -B gate.py
