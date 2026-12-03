#!/bin/bash
# Re-run Stage 2 (needs Stage-1 outputs: data/processed/*, results/05_rf/*). Steps 09 and 10 run on Slurm.
set -euo pipefail
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject; cd $P
L=$P/PROGRESS_LOG_STAGE2.md; logstep(){ echo "- $(date '+%F %T') $1" >> $L; }
source scripts/env_stage2.sh
sbatch --wait scripts/09_stage2_rf_preselection.slurm
sbatch --wait scripts/10_stage2_enet.slurm
logstep "START step11_compare_figures (run_stage2)"
python -P scripts/11_stage2_compare_and_figures.py | tee logs/11_stage2_compare_and_figures.log
logstep "END step11_compare_figures (run_stage2): results/11_stage2_comparison/*"
