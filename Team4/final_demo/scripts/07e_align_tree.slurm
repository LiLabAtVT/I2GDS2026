#!/bin/bash
#SBATCH --job-name=phylo_tree_demo
#SBATCH --account=introtogds
#SBATCH --partition=normal_q
#SBATCH --qos=owl_normal_short
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --array=0-8
#SBATCH --output=logs/07e_align_tree_%A_%a.out
#SBATCH --error=logs/07e_align_tree_%A_%a.err

set -euo pipefail

# IMPORTANT: submit this with `sbatch scripts/07e_align_tree.slurm` from
# inside final_demo/ itself. Do NOT try to resolve the script's own path
# (e.g. via BASH_SOURCE) -- Slurm copies the submitted script to its own
# spool location before running it, so that path does not point back to
# final_demo/ and a job that tries to `mkdir`/`cd` there will fail with a
# permission error. $SLURM_SUBMIT_DIR is the directory `sbatch` was run
# from, which Slurm sets for exactly this purpose.
ROOT="$SLURM_SUBMIT_DIR"
cd "$ROOT"
mkdir -p logs

module load Miniconda3/25.11.1-1
source activate mycoviro

CLADES=(mitovirus_botourmia narna_levi ssRNA_misc ssRNA_neg dsRNA_partiti dsRNA_toti_quad ssDNA hypovirus_fusarivirus endornavirus)
CLADE=${CLADES[$SLURM_ARRAY_TASK_ID]}

IN_FASTA=results/07_phylogeny/clades/${CLADE}.fasta
OUT_DIR=results/07_phylogeny/trees
mkdir -p "$OUT_DIR"

N_SEQ=$(grep -c ">" "$IN_FASTA" || echo 0)
echo "clade=${CLADE} n_seq=${N_SEQ}"

if [ "$N_SEQ" -lt 4 ]; then
  echo "SKIP ${CLADE}: only ${N_SEQ} sequences, not enough for a meaningful bootstrap tree"
  mafft --auto "$IN_FASTA" > "${OUT_DIR}/${CLADE}.aln.fasta" 2>"${OUT_DIR}/${CLADE}.mafft.log" || true
  exit 0
fi

mafft --auto --thread "${SLURM_CPUS_PER_TASK}" "$IN_FASTA" > "${OUT_DIR}/${CLADE}.aln.fasta" 2> "${OUT_DIR}/${CLADE}.mafft.log"

trimal -in "${OUT_DIR}/${CLADE}.aln.fasta" -out "${OUT_DIR}/${CLADE}.trim.fasta" -automated1

# ModelFinder (-m MFP) + ultrafast bootstrap (-B 1000) + SH-aLRT (-alrt 1000)
# -- this is a documented, acceptable deviation from the paper's own 3
# manually-fixed substitution models; standard bootstrap would be far slower.
iqtree -s "${OUT_DIR}/${CLADE}.trim.fasta" -m MFP -B 1000 -alrt 1000 -nt "${SLURM_CPUS_PER_TASK}" -pre "${OUT_DIR}/${CLADE}" -redo

echo "DONE ${CLADE}"
