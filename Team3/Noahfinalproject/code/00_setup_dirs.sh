#!/bin/bash
# Step 00: create the project folder layout under the CURRENT directory (relative paths only).
# Usage: cd <project folder> && bash scripts/00_setup_dirs.sh
# Safe to re-run: mkdir -p leaves existing folders and files untouched.
# Deliberately NOT created here (other steps test for their absence):
#   env/                                       -> scripts/env.sh builds the Python venv only if env/ is missing
#   data/raw/orthofinder/Orthogroup_Sequences  -> run_all.sh extracts the tar only if this folder is missing
#   data/raw/supplementary/source_data         -> made by 02_download_supplementary.sh when it unzips
set -euo pipefail
for d in \
  data/raw/orthofinder data/raw/supplementary data/processed \
  scripts results logs docs \
  results/05_rf results/06_comparison results/07_pca_figures \
  results/09_stage2_inputs results/10_enet results/11_stage2_comparison
do
  mkdir -p "./$d"
done
echo "Folder layout ready under $(pwd)"
