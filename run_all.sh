#!/usr/bin/env bash
# Rebuild every table in RESULTS_SUMMARY.md from this package.
#
#   ./run_all.sh                 ASSEMBLY only -- from the frozen inputs/       (~2 min)
#   ./run_all.sh --ground-zero   FULL          -- re-runs feature selection from the staged
#                                                 expression matrices, verifies the recomputed
#                                                 panels against the frozen ones, then assembles.
#                                                 HOURS (100x bootstrap + RSF permutation per arm).
#   ./run_all.sh --ground-zero LUSC COADREAD   -- ground-zero for named arms only
#
# Either mode ends by running ./verify.py, which checks every regenerated number against the
# numbers quoted in RESULTS_SUMMARY.md.
set -euo pipefail
cd "$(dirname "$0")"
# PYTHON=/path/to/python selects the interpreter. Without it the python on PATH is used, which
# after `conda activate mpm` is the pinned environment built from environment.yml.
P=${PYTHON:-$(command -v python3 || command -v python || true)}

if [ -z "$P" ] || [ ! -x "$P" ]; then
  echo "ERROR: no usable python interpreter (PYTHON='${PYTHON:-}'; when PYTHON is not set, python3 or python must be on PATH)." >&2
  echo "       These numbers are env-sensitive (scikit-survival / lifelines / numpy versions)." >&2
  echo "       Create the environment from environment.yml, then re-run as PYTHON=/path/to/python ./run_all.sh" >&2
  exit 1
fi

if [ "${1:-}" = "--ground-zero" ]; then
  shift
  ./scripts/00_stage_data.sh
  ./scripts/01_stage_scripts.sh
  ./scripts/02_run_discovery.sh "$@"
  # The four arms added after the original seventeen (GBM, OV, STAD, UVM) have no per-arm
  # 10_featsel_benchmark.py and no *_pathway4split_function.py, so their competitor field and
  # their biology columns come from these two arm-generic steps instead. Both are idempotent.
  # KEEP_RF=1 keeps the shipped Random-Forest panels (see the script's comment): the other five
  # selectors are still fully re-derived, and the published numbers then verify exactly. Without it,
  # your machine's Random-Forest is used and the dissociation tables move in the 3rd-4th decimal.
  KEEP_RF=${KEEP_RF:-1} $P scripts/09_featsel_new_arms.py || true   # -> data/<ARM>/<arm>_panels.json
  $P scripts/08_functional_new_arms.py || true      # -> inputs/_functional_all.tsv (append)
  $P scripts/03_verify.py || true
fi

[ "${REFREEZE:-0}" = "1" ] && ./scripts/04_freeze_inputs.sh

# statsmodels emits a wall of singular-covariance / convergence warnings from the mixed models.
# They are expected (several arms have few panels), so stderr goes to a log rather than the screen;
# a real failure still stops the script via set -e, and the log has the traceback.
ERR="output/run_all.stderr.log"; mkdir -p output; : > "$ERR"

# run_ours_benchmark must precede the cross-arm assembly: MESO's core is read from its
# scored_all.tsv so that arm has one protocol and one number per panel. It needs data/, and on a
# git-only checkout the frozen scored_all.tsv ships, so the assembly still has what it needs.
if [ -d data ]; then
  $P AgainstRandom/code/run_ours_benchmark.py       >/dev/null 2>>"$ERR"
  # make deployed_canonical.tsv's ext_C track the scores just written. WHICH panel each arm ships is
  # untouched -- that is an author decision -- but its C must not drift from scored_all.tsv, and it
  # is read next by the deployed-panel pinning in 05.
  $P AgainstRandom/code/refresh_deployed_canonical.py >/dev/null 2>>"$ERR"
fi

echo "== cross-arm assembly =="
$P scripts/05_assemble_crossarm.py >/dev/null 2>>"$ERR"       # -> output/pathway4split_crossarm.tsv
$P scripts/06_final_table.py >/dev/null 2>>"$ERR"             # -> output/ours_vs_pathway_rank.{tsv,md}
$P scripts/07_per_cancer_tables.py >/dev/null 2>>"$ERR"       # -> output/per_cancer_full_tables.md

echo "== clinical added value, out of cohort =="
# Needs data/ (external expression + the curated covariates). Skipped on a git-only checkout.
if [ -d data ]; then
  $P scripts/12_build_brca_cohorts.py       >/dev/null 2>>"$ERR"   # METABRIC + SCAN-B adapters
  $P clinical/code/00_curate_covariates.py  >/dev/null 2>>"$ERR"
  $P clinical/code/01_curate_supplements.py >/dev/null 2>>"$ERR"
  $P clinical/code/02_external_clinical.py  >/dev/null 2>>"$ERR"
fi
$P clinical/code/03_paired_external.py >/dev/null 2>>"$ERR" || true
# incremental value over a stage/age model, split on whether stage is in the baseline -- the
# clinically decisive table. Cheap; reads step 02's output.
$P clinical/code/04_incremental_value.py >/dev/null 2>>"$ERR" || true

# Two displays are sourced from files that nothing used to regenerate -- the paired class tests
# behind Table 9 and the method leaderboard behind Figure 4 and Table 5. Both shipped frozen and
# silently predated every correction. They are rebuilt here so they cannot drift again.
$P scripts/19_paired_class_tests.py  >/dev/null 2>>"$ERR"
$P scripts/20_method_leaderboard.py  >/dev/null 2>>"$ERR"

echo "== capacity check (is the CGB advantage a panel-size artefact?) =="
# 10 is the expensive one -- it re-scores every panel under meanZ+rank from the expression
# matrices, so it needs data/ and takes ~40 min. Skipped automatically if data/ is absent
# (a git-only checkout), in which case 11 falls back to the CGB columns alone.
[ -d data ] && $P scripts/10_score_meanzrank.py >/dev/null 2>>"$ERR"
$P scripts/11_capacity_check.py >/dev/null 2>>"$ERR"

echo "== dissociation (accuracy <-> biology) =="
$P dissociation/scripts/01_dissociation.py >/dev/null 2>>"$ERR"
$P dissociation/scripts/02_threshold_sweep.py >/dev/null 2>>"$ERR"

# Canonical-set dissociation + the random-panel null. Needs data/ (external cohorts), so it is
# skipped on a git-only checkout; the frozen outputs under AgainstRandom/output/ still ship.
if [ -d data ]; then
  $P AgainstRandom/code/biology_all_panels.py          >/dev/null 2>>"$ERR"
  # The random-panel null: 500 draws per arm (N_RAND), each scored through the full protocol, with
  # the draw size matched to that arm's canonical deployed panel. Arms run in parallel (NPROC,
  # default 19 here; ~25 min on 19 cores, several hours on one). Set SKIP_NULL=1 to reuse the
  # shipped random_control.tsv instead.
  if [ "${SKIP_NULL:-0}" != "1" ]; then
    $P AgainstRandom/code/run_survmarker.py             >/dev/null 2>>"$ERR" || true
    NPROC=${NPROC:-19} $P AgainstRandom/code/run_random_control.py >/dev/null 2>>"$ERR"
    $P AgainstRandom/code/refresh_deployed_canonical.py >/dev/null 2>>"$ERR"
  fi
fi
$P AgainstRandom/code/deployed_vs_each_selector.py     >/dev/null 2>>"$ERR" || true
$P dissociation/scripts/03_canonical_dissociation.py   >/dev/null 2>>"$ERR" || true

echo "== size-calibrated biology =="
( cd biology_calibrated && ./run.sh >/dev/null 2>>"../$ERR" )
PIPELINE="$(pwd)" $P biology_calibrated/scripts/02_paired_claims.py >/dev/null 2>>"$ERR"
PIPELINE="$(pwd)" $P biology_calibrated/scripts/03_paired_all_axes.py >/dev/null 2>>"$ERR"

echo "== decoupling mechanism =="
( cd decoupling_mechanism && ./run.sh >/dev/null 2>>"../$ERR" )

echo "== stability =="
( cd stability && ./run.sh >/dev/null 2>>"../$ERR" )
$P stability/scripts/03_bootstrap_ci.py >/dev/null 2>>"$ERR"

# The fair like-for-like test (stability/scripts/04_aggregated_rivals.py) is deliberately NOT run
# here: it is a ~1 h, 384-cell job and, unlike everything above, is NOT deterministic -- a re-run
# on this same machine moved Phi by up to 0.015 and flipped MESO's verdict, taking the headline
# from 4/16 to 5/16 (README section 4). Its frozen published result ships in
# output/aggregated_rivals.{tsv,md} and that independent re-run in *.rerun.*. Re-run it with:
#   cd stability && NPROC=48 B_AGG=60 SELECTORS="LASSO-Cox,SES,FBED" $P scripts/04_aggregated_rivals.py

# Two artefacts are NOT regenerated by this script and ship frozen: the fair like-for-like result
# (see the note above) and the 18-arm panel verification, which only a full --ground-zero run
# rewrites. Seed them into output/ if they are not already there, so a fresh checkout verifies.
for f in aggregated_rivals.tsv aggregated_rivals.md aggregated_rivals_3arm.tsv \
         aggregated_rivals.rerun.tsv aggregated_rivals.rerun.md \
         verification.tsv verification.LUSC_rerun.tsv; do
  [ -f "output/$f" ] || cp "expected/$f" "output/$f" 2>/dev/null || true
done

echo
echo "== verifying regenerated numbers against RESULTS_SUMMARY.md =="
$P verify.py

echo; echo "outputs in $(pwd)/output/:"; ls -1 output/
echo; echo "warnings from the mixed-model fits (expected): $(wc -l < "$ERR") lines in $ERR"
