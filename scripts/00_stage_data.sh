#!/usr/bin/env bash
# Stage ALL raw analysis inputs into Pipeline/data + Pipeline/reference so the package is
# self-contained. Idempotent: re-running only copies what changed.
#
# THIS PACKAGE SHIPS data/ AND reference/ ALREADY STAGED. This script is kept for provenance --
# it documents exactly which upstream file went where -- and re-runs only if the upstream trees
# are present. On a machine that has only this package, it is a no-op and you start at step 02.
# Force a re-stage from a different upstream root with UPSTREAM=/path/to/MS.
set -euo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
UP="${UPSTREAM:-/UPSTREAM/MS}"
if [ ! -d "$UP/Rep" ] || [ ! -d "$UP/Cancer" ] || [ ! -d "$UP/biomarkerRep" ]; then
  echo "[00_stage_data] upstream trees not found under $UP -- data/ and reference/ ship pre-staged"
  echo "                data/      $(du -sh "$HERE/data" 2>/dev/null | cut -f1)"
  echo "                reference/ $(du -sh "$HERE/reference" 2>/dev/null | cut -f1)"
  exit 0
fi
REP="$(cd "$UP/Rep" && pwd)"
CANCER="$(cd "$UP/Cancer" && pwd)"
BIOM="$(cd "$UP/biomarkerRep" && pwd)"
DEP="${DEPMAP:-/UPSTREAM/fs/depmap}"
ARMS="ALL BLCA BRCA CESC COADREAD DLBC HNSC KIRC LAML LGG LIHC LUAD LUSC MESO PAAD SKCM TARGET_ALL UVM"

mkdir -p "$HERE/data" "$HERE/reference"

# --- reference gene sets + DepMap (needed for KEGG ORA and frac_dep) ---
cp -n "$BIOM/DrugAnchored/pathway/kegg_hsa.gmt" "$HERE/reference/" 2>/dev/null || true
cp -n "$REP/hallmark_msigdb2020.gmt" "$HERE/reference/" 2>/dev/null || true
mkdir -p "$HERE/reference/depmap"
for f in CRISPRGeneEffect.csv Model.csv; do
  [ -f "$HERE/reference/depmap/$f" ] || cp "$DEP/$f" "$HERE/reference/depmap/"
done

# --- per-arm training inputs + external cohorts ---
for a in $ARMS; do
  src="$REP/$a"; root="$src"
  [ -f "$src/discovery_ours/blca_log2tpm.tsv" ] && root="$src/discovery_ours"
  [ "$a" = MESO ] && root="$CANCER/MESO"
  d="$HERE/data/$a"; mkdir -p "$d"
  for pat in '*log2tpm.tsv' '*clinical*.tsv' 'split_ids.tsv' '*train_matrix.tsv' \
             'gene_label_map.tsv' 'sample_assignments.tsv' 'final_panel.tsv' \
             'train_tertile_thresholds.tsv' 'panel_*.tsv' '*_panel*.tsv' 'candidate_pool.tsv'; do
    for f in $root/$pat; do [ -e "$f" ] && cp -n "$f" "$d/" 2>/dev/null || true; done
  done
  # external cohorts + any arm-specific data subdirectory, layout preserved:
  # several arms read e.g. tcga_<arm>_xena/ or discovery_ours/ as a SUBPATH, so flattening breaks them
  for sub in external_data external_recovered cache external discovery_ours discovery_herold \
             deployed_origin _build tcga_blca_xena tcga_kirc_xena _manuscript_reference; do
    [ -d "$src/$sub" ] && mkdir -p "$d/$sub" && cp -rn "$src/$sub/." "$d/$sub/" 2>/dev/null || true
  done
done
# MESO's externals live outside Rep
mkdir -p "$HERE/data/MESO/external_data"
cp -n "$BIOM/MESO/_data/expression_blum_external.tsv.gz" "$BIOM/MESO/_data/survival_blum_external.tsv" \
      "$BIOM/MESO/_data/NCI2023_expr.xlsx" "$BIOM/MESO/_data/NCI2023_clinical.csv" \
      "$HERE/data/MESO/external_data/" 2>/dev/null || true

echo "staged -> $HERE/data ($(du -sh "$HERE/data" | cut -f1)), reference ($(du -sh "$HERE/reference" | cut -f1))"
