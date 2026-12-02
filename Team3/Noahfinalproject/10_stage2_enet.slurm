#!/bin/bash
#SBATCH --job-name=s2_enet
#SBATCH --account=introtogds
#SBATCH --partition=normal_q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject/logs/10_stage2_enet_%j.log
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject
cd $P
source scripts/env_stage2.sh
L=$P/PROGRESS_LOG_STAGE2.md
echo "- $(date '+%F %T') START step10_enet (slurm job $SLURM_JOB_ID on $(hostname))" >> $L
Rscript scripts/10_stage2_enet.R $SLURM_CPUS_PER_TASK && \
  echo "- $(date '+%F %T') END step10_enet: results/10_enet (see step10_summary.txt)" >> $L || \
  echo "- $(date '+%F %T') FAILED step10_enet (see logs/10_stage2_enet_${SLURM_JOB_ID}.log)" >> $L
