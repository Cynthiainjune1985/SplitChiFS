#!/usr/bin/env bash
# Why prognostic accuracy and cancer-cell dependency are decoupled.
#   ./run.sh          all arms
#   ./run.sh LUSC     named arms (step 01 only; step 02 needs the full set)
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-$(command -v python3 || command -v python)}
$PY scripts/01_panel_loadings.py "$@"
if [ $# -eq 0 ]; then
  $PY scripts/02_mediation.py            # H1 vs H2, and the quartile table
  $PY scripts/03_mechanism_strength.py   # bootstrapped mediation + the matched-C pair test
  # Step 04 reads the raw DepMap Chronos matrix (~430 MB, ~2 min) to split dependency calls into
  # common-essential vs selective. Skipped automatically if reference/depmap/ is absent.
  if [ -f ../reference/depmap/CRISPRGeneEffect.csv ]; then
    $PY scripts/04_selective_dependency.py
  else
    echo "[skip] 04_selective_dependency.py -- reference/depmap/CRISPRGeneEffect.csv not staged"
  fi
fi
