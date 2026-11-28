#!/usr/bin/env bash
# Copy each arm's discovery + feature-selection + pathway scripts into Pipeline/discovery/<ARM>/.
#
# THIS PACKAGE SHIPS discovery/ ALREADY STAGED (18 arms). Kept for provenance; a no-op when the
# upstream trees are absent. Override the upstream root with UPSTREAM=/path/to/MS.
set -euo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
UP="${UPSTREAM:-/UPSTREAM/MS}"
if [ ! -d "$UP/Rep" ] || [ ! -d "$UP/Cancer" ]; then
  echo "[01_stage_scripts] upstream trees not found under $UP -- discovery/ ships pre-staged"
  echo "                   $(ls "$HERE/discovery" | wc -l) arms, $(find "$HERE/discovery" -name '*.py' | wc -l) scripts"
  exit 0
fi
REP="$(cd "$UP/Rep" && pwd)"; CANCER="$(cd "$UP/Cancer" && pwd)"
ARMS="ALL BLCA BRCA CESC COADREAD DLBC HNSC KIRC LAML LGG LIHC LUAD LUSC MESO PAAD SKCM TARGET_ALL UVM"
for a in $ARMS; do
  src="$REP/$a"; root="$src"
  [ -f "$src/discovery_ours/blca_log2tpm.tsv" ] && root="$src/discovery_ours"
  [ "$a" = MESO ] && root="$CANCER/MESO"
  d="$HERE/discovery/$a"; mkdir -p "$d"
  for pat in '0[0-9]_*.py' '1[0-9]_*.py' '2[0-9]_*.py' '*featsel_benchmark*.py' '*pathway4split*.py' \
             'published_signatures.py' '.signature_lists.py' '*panels.json'; do
    for f in $root/$pat $src/$pat; do [ -e "$f" ] && cp -n "$f" "$d/" 2>/dev/null || true; done
  done
  n=$(ls "$d" 2>/dev/null | wc -l); [ "$n" -eq 0 ] && rmdir "$d" 2>/dev/null || printf "  %-11s %2d scripts\n" "$a" "$n"
done
