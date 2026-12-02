#!/bin/bash
#SBATCH --job-name=peer_review
#SBATCH --account=introtogds
#SBATCH --partition=normal_q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
# Runs the whole analysis (steps 1-4). Submit from inside the peer_review folder:
#   cd peer_review && sbatch run_all.sh            # full run (~5 min)
#   cd peer_review && TEST=1 sbatch run_all.sh     # quick test on 2,000 genes (~1 min)
# Without Slurm:  bash run_all.sh
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
mkdir -p logs results

module reset >/dev/null 2>&1 || true
module load R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

echo "Checking input files..."; (cd input && md5sum -c MD5SUMS)

for s in 01_sample_qc 02_infection_response 03_CH_vs_Am_timing; do
  echo "================ $s  $(date)"
  Rscript scripts/$s.R
done
Rscript -e 'sessionInfo()' > results/sessionInfo.txt
echo "================ reproducibility check"
Rscript scripts/04_check_against_expected.R
echo "finished $(date)"
