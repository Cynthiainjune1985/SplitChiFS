#!/usr/bin/env bash
cd /UPSTREAM/MS/Rep/KIRC/external_recovered
BASE="https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/980/E-MTAB-1980/Files"
mkdir -p EMTAB1980/probes
ok=0; fail=0
for f in $(cat emtab_files.txt); do
  N=$(echo "$f" | grep -oE '[0-9]+')
  out="EMTAB1980/probes/${N}.tsv"
  [ -s "$out" ] && { ok=$((ok+1)); continue; }
  curl -s --max-time 120 "$BASE/$f" | awk -F'\t' '
    NR<=9 && $1=="FEATURES"{for(i=1;i<=NF;i++){if($i=="ProbeName")pn=i; if($i=="gProcessedSignal")gs=i}; hdr=1; next}
    hdr && $1=="DATA"{print $pn"\t"$gs}' > "$out"
  if [ -s "$out" ]; then ok=$((ok+1)); else rm -f "$out"; fail=$((fail+1)); fi
done
echo "EMTAB extract done: ok=$ok fail=$fail" > EMTAB1980/extract.log
