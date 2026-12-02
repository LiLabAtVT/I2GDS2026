#!/bin/bash
# Step 02: download Nature Communications supplementary files for doi:10.1038/s41467-026-68287-6
#   MOESM1 = Supplementary Information (PDF, Figs S1-S14)
#   MOESM2 = Descriptions of Additional Supplementary Files (PDF)
#   MOESM3 = Supplementary Data 1-20 (single XLSX workbook)
#   MOESM6 = Source Data (ZIP)
set -euo pipefail
OUT=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject/data/raw/supplementary
BASE="https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-68287-6/MediaObjects"
cd $OUT
for f in MOESM1_ESM.pdf MOESM2_ESM.pdf MOESM3_ESM.xlsx MOESM6_ESM.zip; do
  n=41467_2026_68287_$f
  [ -s "$n" ] || curl -sfL -A "Mozilla/5.0" -o "$n" "$BASE/$n"
  ls -la "$n"
done
mkdir -p source_data && cd source_data && unzip -o -q ../41467_2026_68287_MOESM6_ESM.zip && find . -type f | head -50
