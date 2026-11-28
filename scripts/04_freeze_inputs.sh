#!/usr/bin/env bash
# Freeze the per-arm result tables the cross-arm assembler consumes into Pipeline/inputs/.
# Run from Pipeline/.  Source of truth: ../Rep/
#
# THIS PACKAGE SHIPS inputs/ ALREADY FROZEN, so you never need this to reproduce the tables --
# only to re-freeze from an upstream Rep/ you have changed. No-op when that tree is absent.
set -euo pipefail
UP="${UPSTREAM:-/UPSTREAM/MS}"
if [ ! -d "$UP/Rep" ]; then
  echo "[04_freeze_inputs] upstream Rep/ not found under $UP -- inputs/ ships pre-frozen, skipping"
  exit 0
fi
SRC="$(cd "$UP/Rep" && pwd)"
DST="$(cd "$(dirname "$0")/.." && pwd)/inputs"
mkdir -p "$DST"

# repo-level: precomputed DepMap/KEGG functional metrics for every panel in every arm
cp -f "$SRC/_functional_all.tsv" "$DST/" 2>/dev/null || true

n=0
for d in "$SRC"/*/; do
  arm=$(basename "$d")
  case "$arm" in MSrep|BIRC5_CEP55|TARGET_ALL_P2) continue;; esac
  out="$DST/$arm"; mkdir -p "$out"; found=0
  for pat in '*featsel_benchmark*.tsv' '*_benchmark.tsv' 'featsel_benchmark_full.tsv' \
             '*pathway_vs_methods*.tsv' 'pathway_full_summary.tsv' \
             '*depmap*.tsv' 'depmap_panels.tsv' \
             '*pathway*.tsv' 'pathway_panels.tsv' \
             '*pathway4split*ranking*.tsv' '*_scored_panels.tsv' \
             'ccng2_metrics.tsv' '*gold_panels.json' '*panels.json' \
             '*pathway4split*panel*.tsv'; do
    for f in "$d"$pat; do
      [ -e "$f" ] || continue
      case "$(basename "$f")" in *enrichment*) continue;; esac
      cp -f "$f" "$out/" && found=1
    done
  done
  if [ "$found" -eq 0 ]; then rmdir "$out" 2>/dev/null || true; else n=$((n+1)); fi
done
echo "frozen: $n arms -> $DST"
du -sh "$DST"
