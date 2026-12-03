#!/bin/bash
#SBATCH --job-name=s2_rfpre
#SBATCH --account=introtogds
#SBATCH --partition=normal_q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject/logs/09_stage2_rf_preselection_%j.log
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject
cd $P
source scripts/env.sh
L=$P/PROGRESS_LOG_STAGE2.md
echo "- $(date '+%F %T') START step09_rf_preselection (slurm job $SLURM_JOB_ID on $(hostname))" >> $L
python -P scripts/09_stage2_rf_preselection.py $SLURM_CPUS_PER_TASK && \
  echo "- $(date '+%F %T') END step09_rf_preselection: results/09_stage2_inputs (see step09_summary.json)" >> $L || \
  echo "- $(date '+%F %T') FAILED step09_rf_preselection (see logs/09_stage2_rf_preselection_${SLURM_JOB_ID}.log)" >> $L
