#!/usr/bin/env bash
# Run one arm's discovery chain (stages 01-05) in one screen mode, in a private work dir.
#
#   run_arm.sh <chi2|logrank> <ARM>
#
# Staging mirrors scripts/02_run_discovery.sh exactly (symlink >50 MB matrices, copy small files,
# link the fixed list of sub-directories, copy the arm's scripts, apply scripts/paths.map), with two
# differences:
#   * the work root is reviewerpush/02_logrank_screen/work/<mode>/<ARM>, never the package's own
#     work/ -- 02_run_discovery.sh starts with `rm -rf work/<ARM>`, so it must not be pointed here;
#   * in logrank mode, patch_screen.py rewrites the screen in stages 02 and 03 before anything runs.
# chi2 mode runs the deposited scripts unmodified: it is the same-machine, same-environment baseline
# that the logrank panels are compared against.
set -uo pipefail
MODE="$1"; a="$2"
HERE="$(cd "$(dirname "$0")/.." && pwd)"            # reviewerpush/02_logrank_screen
PKG="$(cd "$HERE/../.." && pwd)"                     # package root (read-only here)
PY=${PYTHON:-$(command -v python3 || command -v python)}
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} MKL_NUM_THREADS=${MKL_NUM_THREADS:-2} \
       OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-2}

d="$PKG/discovery/$a"; s="$PKG/data/$a"; w="$HERE/work/$MODE/$a"
case "$w" in "$HERE/work/"*) ;; *) echo "refusing to stage outside $HERE/work"; exit 2;; esac
[ -d "$d" ] || { echo "[skip] $a: no scripts"; exit 0; }
rm -rf "$w"; mkdir -p "$w"

for f in "$s"/*; do
  [ -e "$f" ] || continue
  [ -d "$f" ] && continue
  b=$(basename "$f")
  if [ "$(stat -L -c%s "$f" 2>/dev/null || echo 0)" -gt 52428800 ]; then ln -sf "$f" "$w/$b"
  else cp -fL "$f" "$w/$b"; fi
done
for sub in external_data external_recovered cache external discovery_ours discovery_herold \
           deployed_origin _build tcga_blca_xena tcga_kirc_xena _manuscript_reference; do
  [ -d "$s/$sub" ] && ln -sfn "$s/$sub" "$w/$sub"
done
cp "$d"/* "$w/" 2>/dev/null || true
cp -f "$PKG/reference/hallmark_msigdb2020.gmt" "$w/" 2>/dev/null || true

"$PY" - "$w" "$PKG" "$PKG/scripts/paths.map" <<'PYEOF'
import sys, glob, os
w, root, mapfile = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3]
rules = []
for ln in open(mapfile):
    ln = ln.split("#", 1)[0].strip()
    if not ln: continue
    src, dst = ln.split(None, 1); rules.append((src, os.path.join(root, dst.strip())))
rules.sort(key=lambda r: -len(r[0]))
for f in glob.glob(os.path.join(w, "*.py")):
    try: s = open(f).read()
    except Exception: continue
    o = s
    for src, dst in rules: s = s.replace(src, dst)
    if s != o: open(f, "w").write(s)
PYEOF

if [ "$MODE" = "logrank" ]; then
  "$PY" "$HERE/code/patch_screen.py" "$w" || { echo "$a PATCH FAILED"; exit 3; }
fi
# chi2_lm<T>: the deposited chi-square screen, with the arm's landmark replaced by <T> months in
# stages 02 and 03 (the only places it is used). Exactly one assignment per script is asserted.
case "$MODE" in chi2_lm*)
  LMV="${MODE#chi2_lm}"
  "$PY" - "$w" "$LMV" <<'PYEOF' || { echo "$a LANDMARK PATCH FAILED"; exit 3; }
import re, sys, os
w, T = sys.argv[1], float(sys.argv[2])
for f in ("02_4split_discovery.py", "03_bootstrap_stability.py"):
    p = os.path.join(w, f); s = open(p).read()
    s2, n = re.subn(r"^LANDMARK *= *[0-9.]+", f"LANDMARK = {T}   # reviewerpush: fixed-rule landmark", s, flags=re.M)
    assert n == 1, f"{f}: expected 1 LANDMARK assignment, found {n}"
    if f.startswith("02"):
        # The deposited 02 crashes (np.concatenate of nothing) when fewer than two genes survive the
        # 2-way intersection. 03 already guards this exact case; give 02 the same guard. It is a
        # no-op whenever K >= 2, i.e. in every configuration the package itself runs.
        old = "def all_pairs_chi2(Mv, yc, yt, pcf, Nsam, snp_idx):\n    K = len(snp_idx)\n"
        assert s2.count(old) == 1, "all_pairs_chi2 header not found"
        s2 = s2.replace(old, old + "    if K < 2: return np.zeros(0), np.zeros((0, 2), dtype=np.int32)   # reviewerpush guard (as in 03)\n")
    open(p, "w").write(s2)
print(f"[landmark] {w}: LANDMARK -> {T}")
PYEOF
;; esac

cd "$w" || exit 1
run() {
  local lbl="$1"; shift
  local f; f=$(ls $@ 2>/dev/null | head -1)
  [ -n "$f" ] || { echo "$MODE $a $lbl SKIP(no script)"; return 0; }
  local t0=$SECONDS
  if timeout 7200 "$PY" "$f" >"$w/${lbl}.log" 2>&1; then echo "$MODE $a $lbl OK $((SECONDS-t0))s"
  else echo "$MODE $a $lbl FAILED $((SECONDS-t0))s (see $w/${lbl}.log)"; return 1; fi
}
run 01_train_matrix   '*build_train_matrix*.py'  &&
run 02_discovery      '*4split_discovery*.py'    &&
run 03_bootstrap      '*bootstrap_stability*.py' &&
run 04_lasso_distill  '*lasso_distill*.py'       &&
run 05_train_validate '*train_validate*.py'
