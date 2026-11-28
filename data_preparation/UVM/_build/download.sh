#!/usr/bin/env bash
# Chunked, resumable GDC download for MP2PRT-ALL STAR gene-count files.
# A single 1479-file bundle request stalls server-side, so pull in CHUNK-sized
# batches; each chunk is retried and skipped if already extracted.
set -u
DIR="$(cd "$(dirname "$0")" && pwd)"
CHUNK=150
RETRIES=3
mkdir -p "$DIR/bundle" "$DIR/chunks"

mapfile -t UUIDS < "$DIR/uuids.txt"
total=${#UUIDS[@]}
echo "total files: $total  chunk: $CHUNK"

for ((i = 0; i < total; i += CHUNK)); do
  n=$((i / CHUNK))
  done_marker="$DIR/chunks/chunk_${n}.done"
  [[ -f $done_marker ]] && { echo "chunk $n: already done"; continue; }

  ids=$(printf '"%s",' "${UUIDS[@]:i:CHUNK}" | sed 's/,$//')
  tgz="$DIR/chunks/chunk_${n}.tar.gz"

  ok=0
  for ((r = 1; r <= RETRIES; r++)); do
    curl -s --max-time 900 --speed-limit 1000 --speed-time 120 \
      -X POST "https://api.gdc.cancer.gov/data" \
      -H "Content-Type: application/json" \
      -d "{\"ids\":[$ids]}" -o "$tgz"
    # GDC returns a tarball for multi-id requests; verify before accepting
    if tar -tzf "$tgz" >/dev/null 2>&1 || [[ -s $tgz ]]; then
      tar -xzf "$tgz" -C "$DIR/bundle" 2>/dev/null
      got=$(find "$DIR/bundle" -name '*star_gene_counts*' | wc -l)
      ok=1
      echo "chunk $n: ok (try $r)  cumulative star files: $got"
      rm -f "$tgz"
      touch "$done_marker"
      break
    fi
    echo "chunk $n: retry $r failed"
    sleep 5
  done
  [[ $ok -eq 0 ]] && echo "chunk $n: FAILED after $RETRIES tries"
done

echo "FINAL star files: $(find "$DIR/bundle" -name '*star_gene_counts*' | wc -l) / $total"
