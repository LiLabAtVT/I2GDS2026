#!/bin/bash
# Step 01: download OrthoFinder deposit from Figshare (doi:10.6084/m9.figshare.30811226)
# 1kp_sequences.zip (2.2 GB) is intentionally skipped: it is used only for phylogeny validation (Fig S8), not the ML analysis.
set -euo pipefail
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject
OUT=$P/data/raw/orthofinder
cd $OUT
curl -sL https://api.figshare.com/v2/articles/30811226 -o figshare_30811226_metadata.json
for pair in "Orthofinder46.zip 60151691" "Orthogroup_Sequences.tar.gz 60151694" "log_orthofinder.txt 60151700" "199.fa 60151703"; do
  set -- $pair
  [ -s "$1" ] && echo "exists: $1" && continue
  wget -q -O "$1" "https://ndownloader.figshare.com/files/$2"
done
python3 - <<'PY'
import json,hashlib,os
d=json.load(open('figshare_30811226_metadata.json'))
for f in d['files']:
    if os.path.exists(f['name']):
        m=hashlib.md5(open(f['name'],'rb').read()).hexdigest()
        print(f['name'], 'md5 OK' if m==f.get('supplied_md5',m) else f'MD5 MISMATCH {m} vs {f.get("supplied_md5")}')
PY
