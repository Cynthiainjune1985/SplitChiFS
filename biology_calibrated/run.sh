#!/usr/bin/env bash
# Size-calibrated panel biology for every arm.  Adds a null matched to PANEL SIZE
# (and to expression decile for the DepMap axis), which the crossarm tables lack.
#   ./run.sh            all arms
#   ./run.sh LUSC BRCA  named arms
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-$(command -v python3 || command -v python)}
OUT=./output PIPELINE="$(cd .. && pwd)" $PY scripts/01_biology_by_kind.py "$@"
