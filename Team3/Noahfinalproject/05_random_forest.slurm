#!/bin/bash
#SBATCH --job-name=rf_saline
#SBATCH --account=introtogds
#SBATCH --partition=normal_q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject/logs/05_random_forest_%j.log
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject
cd $P
source scripts/env.sh
echo "- $(date '+%F %T') START step05_random_forest (slurm job $SLURM_JOB_ID on $(hostname))" >> $P/PROGRESS_LOG.md
python -P scripts/05_random_forest.py $SLURM_CPUS_PER_TASK && \
  echo "- $(date '+%F %T') END step05_random_forest: outputs in results/05_rf (see run_summary.json)" >> $P/PROGRESS_LOG.md || \
  echo "- $(date '+%F %T') FAILED step05_random_forest (see logs/05_random_forest_${SLURM_JOB_ID}.log)" >> $P/PROGRESS_LOG.md
