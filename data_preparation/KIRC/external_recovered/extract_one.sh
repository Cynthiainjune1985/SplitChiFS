#!/usr/bin/env bash
f="$1"; N=$(echo "$f" | grep -oE '[0-9]+')
out="EMTAB1980/probes/${N}.tsv"
[ -s "$out" ] && exit 0
curl -s --max-time 120 "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/980/E-MTAB-1980/Files/$f" | awk -F'\t' '
  $1=="FEATURES"{for(i=1;i<=NF;i++){if($i=="ProbeName")pn=i; if($i=="gProcessedSignal")gs=i}; hdr=1; next}
  hdr && $1=="DATA" && pn && gs {print $pn"\t"$gs}' > "$out"
[ -s "$out" ] || rm -f "$out"
