#!/bin/bash
# Re-run the whole pipeline. Steps 01-02 skip files that already exist.
# Step 05 is compute-heavy: submitted to Slurm (account introtogds). Steps 06-07 need its outputs.
set -euo pipefail
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject; cd $P
logstep(){ echo "- $(date '+%F %T') $1" >> $P/PROGRESS_LOG.md; }
bash scripts/01_download_orthofinder.sh   2>&1 | tee logs/01_download_orthofinder.log
[ -d data/raw/orthofinder/Orthogroup_Sequences ] || (cd data/raw/orthofinder && tar xzf Orthogroup_Sequences.tar.gz)
[ -f data/raw/orthofinder/Orthofinder46/SequenceIDs.txt ] || (cd data/raw/orthofinder && unzip -o -q Orthofinder46.zip 'Orthofinder46/SequenceIDs.txt' 'Orthofinder46/SpeciesIDs46.txt' -d .)
bash scripts/02_download_supplementary.sh 2>&1 | tee logs/02_download_supplementary.log
source scripts/env.sh
logstep "START step03 (run_all)"; python -P scripts/03_build_and_verify_matrix.py | tee logs/03_build_and_verify_matrix.log; logstep "END step03 (run_all)"
logstep "START step04 (run_all)"; python -P scripts/04_species_labels.py | tee logs/04_species_labels.log; logstep "END step04 (run_all)"
JID=$(sbatch --parsable --wait scripts/05_random_forest.slurm)   # --wait blocks until the job ends
logstep "START step06 (run_all)"; python -P scripts/06_compare_to_authors.py | tee logs/06_compare_to_authors.log; logstep "END step06 (run_all)"
logstep "START step07 (run_all)"; python -P scripts/07_pca_and_figures.py | tee logs/07_pca_and_figures.log; logstep "END step07 (run_all)"
