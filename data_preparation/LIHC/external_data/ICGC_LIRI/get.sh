#!/usr/bin/env bash
k="$1"; out="parts/$(echo "$k" | tr '/' '_')"
[ -s "$out" ] && exit 0
curl -s --max-time 180 --retry 3 "https://object.genomeinformatics.org/icgc25k-open/$k" -o "$out"
