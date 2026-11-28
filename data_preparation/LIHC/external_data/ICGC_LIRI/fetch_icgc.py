"""Fetch ICGC LIRI-JP exp_seq + donor shards from the ICGC-ARGO legacy object store.
The DCC closed June 2024; release_28 survives in the open S3 bucket, sharded per donor."""
import json, gzip, io, urllib.request
from concurrent.futures import ThreadPoolExecutor
BASE = "https://object.genomeinformatics.org/icgc25k-open/"
K = json.load(open("keys.json"))

def get(key, tries=3):
    for t in range(tries):
        try:
            raw = urllib.request.urlopen(BASE + key, timeout=120).read()
            return gzip.decompress(raw).decode("utf8", "replace")
        except Exception:
            if t == tries - 1:
                return ""
    return ""

for kind in ("exp", "donor"):
    with ThreadPoolExecutor(12) as ex:
        parts = list(ex.map(get, K[kind]))
    ok = sum(1 for p in parts if p)
    with open(f"{kind}_raw.tsv", "w") as f:
        hdr_written = False
        for p in parts:
            if not p:
                continue
            lines = p.rstrip("\n").split("\n")
            if not hdr_written:
                f.write(lines[0] + "\n"); hdr_written = True
            f.writelines(l + "\n" for l in lines[1:])
    print(f"{kind}: {ok}/{len(K[kind])} parts ok")
