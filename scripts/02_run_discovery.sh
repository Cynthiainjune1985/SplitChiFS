#!/usr/bin/env bash
# GROUND-ZERO re-execution: rebuild an arm's panels from its expression matrix.
#
# Each arm's scripts resolve inputs as {dirname(__file__)}/<file>, so we materialise a working
# directory per arm containing the staged data (symlinked, no copy) + the arm's own scripts,
# patch the two hardcoded absolute paths (DepMap, KEGG gmt) to the staged reference copies, then
# run the chain in place.
#
#   ./02_run_discovery.sh LUSC              # one arm
#   ./02_run_discovery.sh                   # every arm that has a feature-selection script
#
# Stages run (skipped silently if the arm lacks that script):
#   01 build_train_matrix -> 02 4split_discovery -> 03 bootstrap -> 04 lasso_distill
#   -> 05 train_validate  -> 10 featsel_benchmark (THE SIX FS METHODS)
#   -> *_pathway4split_pipeline.py
# Outputs land in work/<ARM>/ and are diffed against the frozen inputs/ by 03_verify.py.
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
PY=${PYTHON:-$(command -v python3 || command -v python)}
# THE ANALYSIS SET IS 19 CANCERS. discovery/ holds 21 directories; GBM and TARGET_ALL are dropped
# by the redundant-disease rule (see scripts/_arm_io.py::EXCLUDE_ARMS -- TARGET_ALL duplicates ALL
# exactly, GBM duplicates LGG as glioma with a fifth of the external evidence). Re-deriving panels
# for arms no table reports on wastes an hour per arm and invites a 21-arm denominator downstream.
# Naming an arm explicitly still runs it: ./02_run_discovery.sh GBM
ARMS=${*:-$(ls "$HERE/discovery" | grep -vxE 'GBM|TARGET_ALL')}

for a in $ARMS; do
  d="$HERE/discovery/$a"; s="$HERE/data/$a"; w="$HERE/work/$a"
  [ -d "$d" ] || { echo "[skip] $a: no scripts"; continue; }
  rm -rf "$w"; mkdir -p "$w"

  # data: symlink ONLY the large read-only matrices; COPY everything else.
  # Scripts write outputs like final_panel.tsv into their own directory -- if that name is a
  # symlink into data/, the write goes THROUGH it and destroys the staged input. Copy = safe.
  for f in "$s"/*; do
    [ -e "$f" ] || continue
    # directories are handled by the explicit sub-list below, not here. That list is fixed on
    # purpose: exposing extra subdirectories would let a script take a different branch and stop
    # matching the frozen inputs.
    [ -d "$f" ] && continue
    b=$(basename "$f")
    if [ "$(stat -c%s "$f" 2>/dev/null || echo 0)" -gt 52428800 ]; then
      ln -sf "$f" "$w/$b"          # >50 MB: expression matrices, never written by the chain
    else
      cp -f "$f" "$w/$b"           # small: copy, so outputs cannot clobber staged inputs
    fi
  done
  for sub in external_data external_recovered cache external discovery_ours discovery_herold \
             deployed_origin _build tcga_blca_xena tcga_kirc_xena _manuscript_reference; do
    [ -d "$s/$sub" ] && ln -sfn "$s/$sub" "$w/$sub"
  done
  cp "$d"/* "$w/" 2>/dev/null || true

  # The pathway4split pipelines look for the Hallmark gene sets beside themselves first and only
  # fall back to a gseapy download cache under $HOME, which no longer exists on any machine. Put
  # the staged copy in the work dir so the in-tree branch is the one that fires.
  cp -f "$HERE/reference/hallmark_msigdb2020.gmt" "$w/" 2>/dev/null || true

  # repoint the two hardcoded absolute paths at the staged reference copies
  $PY - "$w" "$HERE" "$HERE/scripts/paths.map" <<'PYEOF'
import sys, glob, os
w, root, mapfile = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3]

# Longest source path first, so "/UPSTREAM/fs/depmap" is rewritten before "/UPSTREAM/fs".
rules = []
for ln in open(mapfile):
    ln = ln.split("#", 1)[0].strip()
    if not ln:
        continue
    src, dst = ln.split(None, 1)
    rules.append((src, os.path.join(root, dst.strip())))
rules.sort(key=lambda r: -len(r[0]))

missing = sorted({d for _, d in rules if not os.path.exists(d)})
if missing:
    print("  [warn] paths.map targets absent from this package: " + ", ".join(missing))

for f in glob.glob(os.path.join(w, "*.py")):
    try:
        s = open(f).read()
    except Exception:
        continue
    o = s
    for src, dst in rules:
        s = s.replace(src, dst)
    if s != o:
        open(f, "w").write(s)
PYEOF

  echo "=========== $a ==========="
  ( cd "$w" || exit 1
    run() {   # run() <label> <glob>  -- first match only, tolerate absence
      local lbl="$1"; shift
      local f; f=$(ls $@ 2>/dev/null | head -1)
      [ -n "$f" ] || { echo "  [skip] $lbl (no script)"; return 0; }
      printf "  %-22s %-34s " "$lbl" "$(basename "$f")"
      if timeout 3600 "$PY" "$f" >"$w/${lbl}.log" 2>&1; then echo "OK"
      else echo "FAILED (see work/$a/${lbl}.log)"; fi
    }
    # match stages by FUNCTION, not number prefix: DLBC has BOTH 01_benchmark.py and
    # 01_build_train_matrix.py, and a bare '01_*.py' glob picks the benchmark -- silently
    # running the wrong script in the train-matrix slot.
    run 01_train_matrix   '*build_train_matrix*.py'
    run 02_discovery      '*4split_discovery*.py'
    run 03_bootstrap      '*bootstrap_stability*.py'
    run 04_lasso_distill  '*lasso_distill*.py'
    run 05_train_validate '*train_validate*.py'
    run 10_featsel        '*featsel_benchmark*.py'
    run 20_pathway4split  '*pathway4split_pipeline.py'
  )
done
echo; echo "work dirs: $HERE/work"
