#!/usr/bin/env bash
# Re-fetch the 261 CPTAC-CCRCC open-access STAR-Counts RNA-seq files from GDC into raw/.
# (raw/ is not shipped to save 1.1 GB; the derived expr_symbol.tsv IS shipped. Run this only to
#  regenerate expr_symbol.tsv from scratch, then: python build_cptac.py)
set -e
cd "$(dirname "$0")"
python3 - <<'PY'
import json
ids=list(json.load(open("case2file.json")).values())
open("payload.json","w").write(json.dumps({"ids":ids}))
print(len(ids),"file ids")
PY
curl -s -X POST "https://api.gdc.cancer.gov/data" -H "Content-Type: application/json" \
     -d @payload.json -o bundle.tar.gz
mkdir -p raw && tar xzf bundle.tar.gz -C raw && rm -f bundle.tar.gz payload.json
echo "done -> raw/ ; now: python build_cptac.py"
