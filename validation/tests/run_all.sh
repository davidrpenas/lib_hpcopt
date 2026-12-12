#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 -m pytest tests/unit -v
python3 run_validation.py --out results/selfcheck
echo "ALL GREEN"
