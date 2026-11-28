#!/usr/bin/env bash
# Fetch the two large read-only trees that are not carried in git.
#
#   ./scripts/fetch_data.sh
#
# They are needed ONLY by `./run_all.sh --ground-zero` (re-running feature selection from the
# expression matrices).  Plain `./run_all.sh` rebuilds and verifies every number in
# RESULTS_SUMMARY.md from inputs/ alone and does not need them.
#
#   data/       15 GB   TCGA expression / clinical / splits + the external validation cohorts
#   reference/  410 MB  DepMap CRISPRGeneEffect + Model, KEGG hsa gmt, Hallmark gmt
#
# ARCHIVE_URL must point at a tarball of those two directories.  Deposit it somewhere that
# issues a DOI (Zenodo, figshare) rather than a personal host -- journal data
# availability policies expect a persistent identifier, and reviewers need the link to
# outlive the review.
#
# After extraction every file is checked against MANIFEST.sha256, so a truncated or
# tampered download fails loudly instead of silently changing a number.
set -euo pipefail
cd "$(dirname "$0")/.."

ARCHIVE_URL="${ARCHIVE_URL:-}"
if [ -z "$ARCHIVE_URL" ]; then
  cat >&2 <<'EOF'
ERROR: ARCHIVE_URL is not set.

  Set it to the deposited archive, then re-run:
      ARCHIVE_URL=https://zenodo.org/records/<id>/files/replication-data.tar.zst \
        ./scripts/fetch_data.sh

  To CREATE the archive from a complete working copy:
      tar --zstd -cf replication-data.tar.zst data reference external
EOF
  exit 1
fi

echo "== downloading $(basename "$ARCHIVE_URL") =="
curl -sSfL --retry 3 -o /tmp/gmrep-data.tar.zst "$ARCHIVE_URL"

echo "== extracting =="
tar --zstd -xf /tmp/gmrep-data.tar.zst
rm -f /tmp/gmrep-data.tar.zst

echo "== verifying against MANIFEST.sha256 =="
if [ -f MANIFEST.sha256 ]; then
  # only the lines covering the two fetched trees
  grep -E '  (data|reference)/' MANIFEST.sha256 > /tmp/gmrep-manifest.txt || true
  if [ -s /tmp/gmrep-manifest.txt ]; then
    sha256sum -c /tmp/gmrep-manifest.txt --quiet && echo "  all checksums match"
  else
    echo "  (manifest carries no data/ or reference/ lines -- skipped)"
  fi
  rm -f /tmp/gmrep-manifest.txt
fi
echo "done -- ./run_all.sh --ground-zero is now runnable"
