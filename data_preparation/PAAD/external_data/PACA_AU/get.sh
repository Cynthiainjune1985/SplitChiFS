#!/usr/bin/env bash
k="$1"; [ -z "$k" ] && exit 0
out="parts/$(echo "$k" | tr '/' '_')"
[ -s "$out" ] && head -c2 "$out" | od -An -tx1 | grep -q "1f 8b" && exit 0
curl -s --max-time 180 --retry 3 "https://object.genomeinformatics.org/icgc25k-open/$k" -o "$out"
