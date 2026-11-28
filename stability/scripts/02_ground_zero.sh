#!/usr/bin/env bash
# GROUND-ZERO re-run of selection stability: recompute stability_jaccard.tsv from the expression
# matrix, per arm, then diff against the frozen copy.
#
#   ./02_ground_zero.sh LUSC          # one arm
#   ./02_ground_zero.sh               # every arm with a 12_stability_jaccard.py
#
# Each 12_stability_jaccard.py reads its inputs from {dirname(__file__)}, so we materialise a work
# dir per arm holding the staged expression data (from ../../data, symlinked -- read-only) + the
# arm's stability script, then run it. Recompute vs frozen is printed at the end.
#
# 8 seeds x (bootstrap-aggregated ours + RSF-based RFE + 5 selectors) per arm -> ~5-15 min each.
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"          # Pipeline/stability
DATA="$(cd "$HERE/../data" && pwd)"                # staged expression matrices
PY=${PYTHON:-$(command -v python3 || command -v python)}
ARMS=${*:-$(ls "$HERE/inputs")}

for a in $ARMS; do
  sc="$HERE/inputs/$a/12_stability_jaccard.py"
  [ -f "$sc" ] || { echo "[skip] $a: no 12_stability_jaccard.py"; continue; }
  s="$DATA/$a"; w="$HERE/work/$a"
  [ -d "$s" ] || { echo "[skip] $a: no staged data"; continue; }
  rm -rf "$w"; mkdir -p "$w"

  # data: symlink read-only matrices/clinical/split; the stability script writes only its own tsv
  for f in "$s"/*; do [ -e "$f" ] && ln -sf "$f" "$w/$(basename "$f")"; done
  for sub in external_data external_recovered cache external discovery_ours; do
    [ -d "$s/$sub" ] && ln -sfn "$s/$sub" "$w/$sub"
  done
  cp "$sc" "$w/"

  printf "  %-11s " "$a"
  if timeout 3600 "$PY" "$w/12_stability_jaccard.py" >"$w/run.log" 2>&1; then
    $PY - "$w" "$HERE/inputs/$a" <<'PYEOF'
import sys, pandas as pd, os
w, inp = sys.argv[1], sys.argv[2]
a = os.path.join(w, "stability_jaccard.tsv"); b = os.path.join(inp, "stability_jaccard.tsv")
if not os.path.exists(a): print("RAN but no output"); raise SystemExit
X = pd.read_csv(a, sep="\t"); Y = pd.read_csv(b, sep="\t")
mc = next((c for c in X.columns if "method" in c.lower()), X.columns[0])
pc = next((c for c in X.columns if "phi" in c.lower() or "nogueira" in c.lower()), None)
xo = float(X[X[mc].astype(str).str.contains("ours", case=False)][pc].iloc[0])
yo = float(Y[Y[mc].astype(str).str.contains("ours", case=False)][pc].iloc[0])
d = abs(xo - yo)
print(f"ours Φ recomputed={xo:.3f} frozen={yo:.3f}  Δ={d:.3f}  "
      + ("REPRODUCES" if d < 0.02 else "DIFFERS (RF/RSF non-determinism affects the pool)"))
PYEOF
  else
    echo "FAILED (see work/$a/run.log)"
  fi
done
echo; echo "work dirs: $HERE/work"
