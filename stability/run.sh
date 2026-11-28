#!/usr/bin/env bash
# Reproduce the stability headline.  ./run.sh            aggregate frozen (seconds)
#                                    ./run.sh --ground-zero [ARM...]  recompute from expression (min)
set -euo pipefail; cd "$(dirname "$0")"
P=${PYTHON:-$(command -v python3 || command -v python)}
[ "${1:-}" = "--ground-zero" ] && { shift; ./scripts/02_ground_zero.sh "$@"; }
$P scripts/01_aggregate_stability.py
