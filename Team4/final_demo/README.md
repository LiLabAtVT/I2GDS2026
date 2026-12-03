# Demo: Mycovirus Phylogeny Pipeline

This is a self-contained, runnable demo of **one stage** — RdRp phylogeny
reconstruction — from a larger project that reproduces the metatranscriptomic
mycovirus-discovery pipeline of:

> Ruiz-Padilla A, Rodríguez-Romero J, Gómez-Cid I, Pacifico D, Ayllón MA. 2021.
> *Novel mycoviruses discovered in the mycovirome of a necrotrophic fungus.*
> mBio 12:e03705-20. https://doi.org/10.1128/mBio.03705-20

The larger project assembled and curated 91 mycoviruses from 29 pooled
*Botrytis cinerea* RNA-seq libraries (17 Spanish, 12 Italian). **This demo
starts after that curation is already done** — you're given the curated virus
table and their predicted proteins as input — and walks through building
phylogenetic trees to confirm the viruses cluster where the paper says they
should.

## What you'll do

For each of 9 virus "clades" (groupings that match the paper's own Figures
4, 5, 7, 9, 11, and 12):

1. Pull out the RdRp (RNA-dependent RNA polymerase) or Rep protein for each of
   our 91 curated viruses.
2. Download the same reference sequences the paper used for its own trees,
   directly from GenBank.
3. Combine our sequences with the paper's references into one FASTA per
   clade.
4. Align, trim, and build a maximum-likelihood tree for each clade
   (MAFFT → trimAl → IQ-TREE).
5. Root each tree and run a specific biological sanity check: do the four
   "binarnaviruses" (BcBNV1/2/3/5) form their own clean clade, separate from
   true narnaviruses and from an unrelated "Matryoshka RNA virus"? The paper
   says yes — your job is to confirm it computationally.

## Why this matters

A BLAST hit alone only tells you a sequence is *similar* to something in a
database — it doesn't tell you where it actually sits evolutionarily relative
to known virus families. Phylogenetic trees are the real test of whether a
"new virus" claim is well-supported: if BcBNV1/2/3/5 didn't form a clean
clade separate from ordinary narnaviruses, the paper's claim that these are a
genuinely distinct lineage (a new genus, *Binarnavirus*) would be in
question. This step is where that claim gets tested.

## What's provided vs. what you build

**Provided (in `results/`):**
- `results/05_curated_viruses.tsv` — the 91 curated viruses x 106 segment
  rows (virus_id, virus_name, segment, which contig represents each one).
- `results/05_curation/orf_best.fasta` — the predicted protein sequence for
  every one of those contigs.

**Provided (in `scripts/`):**
- `07b_reference_accessions.tsv` — 251 GenBank accessions, hand-transcribed
  from the paper's own tree figures, each tagged with which clade it belongs
  to. You don't need to re-derive this — it's the paper's own reference set.

**You run (in order):** `07a` → `07c` → `07d` → `07e` (Slurm) → `07f`. Each
step's output is the next step's input — this directory layout and the
scripts' relative paths already match up, so you shouldn't need to edit
anything except where noted below.

## 1. Set up your environment

This was built and tested on VT ARC (the `owl` cluster). You'll need your own
project-accessible Slurm account (`introtogds` is used below — change it in
`scripts/07e_align_tree.slurm` if yours differs) and a conda environment with
MAFFT, trimAl, IQ-TREE, NCBI's `edirect` tools (for `efetch`), and Biopython.

```bash
module load Miniconda3/25.11.1-1
conda env create -f envs/mycoviro.yml -n mycoviro
# if that's slow or conflicts, you can instead build it by hand:
#   conda create -n mycoviro -c conda-forge -c bioconda \
#     mafft trimal iqtree=3 entrez-direct biopython -y
source activate mycoviro
```

Verify the key tools are on your PATH:

```bash
mafft --version
trimal --version
iqtree --version
efetch -version
python3 -c "import Bio; print(Bio.__version__)"
```

## 2. Step 1 — extract our own RdRp/Rep proteins

```bash
python3 scripts/07a_extract_rdrp.py
```

**What it does:** for each of the 91 curated viruses, picks out the one
protein that carries the RdRp (or, for the single ssDNA virus, the
replication-associated Rep protein), and tags it with which of the 9 clades
it belongs to. For 12 viruses with more than one genome segment, the RdRp
isn't always on the longest segment — this is hardcoded from the paper's own
text (see the comments in the script for the one counterintuitive case,
*Botrytis cinerea* mycovirus 4, where the RdRp is on the third-longest
segment, RNA3).

**Expect:** `wrote 89 RdRp/Rep proteins ... skipped 2 (no clade assigned)`.
(Two curated "viruses" — a polymycovirus and a plant cucumber mosaic virus —
don't belong to any of the paper's mycovirus clades and are intentionally
left out of the phylogeny.)

**Output:** `results/07_phylogeny/our_rdrp_proteins.fasta` and
`our_rdrp_meta.tsv`.

## 3. Step 2 — fetch the paper's reference sequences

```bash
python3 scripts/07c_fetch_references.py
```

**What it does:** downloads all 251 reference accessions from GenBank via
`efetch`, picking the correct annotated protein by keyword when a record has
more than one gene (e.g. a phage genome has both a coat protein and a
replicase — we want the replicase).

**Requires internet access** — run this on an ARC login node, *not* inside a
Slurm compute job (ARC compute nodes may not have outbound internet).
This takes a few minutes (251 sequential NCBI requests, rate-limited to be a
polite API citizen).

**Expect:** `TOTAL ok=251 fail=0 of 251`. If you see failures, check
`results/07_phylogeny/fetch_references.log` — a transient NCBI timeout is
usually fixed by just re-running the script (it's idempotent; already-fetched
clades get overwritten cleanly).

**Output:** `results/07_phylogeny/ref_proteins/<clade>.fasta` (one file per
clade).

## 4. Step 3 — build one combined FASTA per clade

```bash
python3 scripts/07d_build_clade_fastas.py
```

**What it does:** merges your own proteins (`OUR__` prefix) with the
downloaded references (`REF__` prefix) into one alignment-ready FASTA per
clade.

**Output:** `results/07_phylogeny/clades/<clade>.fasta` (9 files) and
`clade_summary.tsv`.

## 5. Step 4 — align, trim, and build trees (Slurm)

**Run this from inside `final_demo/` itself** (i.e. `cd` here first, then
submit) — the script finds its own working directory via
`$SLURM_SUBMIT_DIR`, which Slurm sets to wherever you ran `sbatch` from:

```bash
cd final_demo   # if you aren't already here
sbatch scripts/07e_align_tree.slurm
squeue --me   # watch it run
```

**What it does:** a 9-task Slurm array job, one task per clade. Each task
runs `mafft --auto` (alignment) → `trimal -automated1` (trim
poorly-aligned columns) → `iqtree -m MFP -B 1000 -alrt 1000` (ModelFinder
picks the best-fit substitution model automatically, then 1,000 ultrafast
bootstrap + 1,000 SH-aLRT replicates for branch support). Clades with fewer
than 4 sequences (just `endornavirus`, with only 2) are aligned but skipped
for tree-building — IQ-TREE's bootstrap isn't meaningful with that few taxa.

**Before you submit:** check `#SBATCH --account=` in the script matches your
own Slurm account (`sacctmgr show assoc user=$USER` will tell you what
you have access to).

**Runtime:** roughly 1–7 minutes per clade depending on how many sequences it
has (9–77 sequences across the 9 clades); the whole array typically finishes
within 10–15 minutes of actually starting to run (queue wait time varies).

**Output:** `results/07_phylogeny/trees/<clade>.{aln.fasta,trim.fasta,treefile,iqtree,...}`.

## 6. Step 5 — root the trees and check the key biological claim

```bash
python3 scripts/07f_validate_and_report.py
```

**Why this step exists and isn't optional:** IQ-TREE's maximum-likelihood
search produces an *unrooted* tree — the root you see in the raw `.treefile`
is an arbitrary artifact of how the file happens to be written, not a
biological statement about ancestry. Running a "does clade X form a clean
group" test directly on that raw file gives meaningless answers. This script
roots every tree properly first (on a known outgroup where one is in our
reference set — e.g. bacteriophages for the narnavirus/binarnavirus clade,
since narnaviruses and their phage-like relatives share that outgroup — or by
midpoint otherwise), *then* runs the test.

**What to look for in the output:**

```
--- Binarnavirus/narnavirus/Matryoshka validation (key paper test case) ---
Binarnavirus tips found (4): [...]
...
RESULT: PASS -- binarnavirus clade (BcBNV1/2/3/5, plus only its known
non-Botrytis Binarnavirus-genus relatives) is cleanly separated from
true narnaviruses and Matryoshka RNA virus 1, matching the paper.
```

If you get `PASS`, you've independently reproduced the paper's core
phylogenetic claim about this virus group using your own tree-building run.

**Output:** `results/07_phylogeny/trees/<clade>.rooted.treefile` (one per
clade with a tree) plus the printed summary table and validation report.

## 7. (Optional) Make a figure

If you want a picture instead of (or alongside) the raw Newick tree, this
will render every rooted tree to PDF/SVG, marking your own sequences in red:

```bash
python3 - <<'PY'
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo
from pathlib import Path

TREES = Path("results/07_phylogeny/trees")
for treefile in sorted(TREES.glob("*.rooted.treefile")):
    tree = Phylo.read(str(treefile), "newick")
    fig = plt.figure(figsize=(12, max(6, tree.count_terminals() * 0.22)))
    ax = fig.add_subplot(1, 1, 1)
    def label_func(c):
        if c.name is None: return None
        parts = c.name.split("|")
        tag, name = parts[0], parts[1].replace("_", " ") if len(parts) > 1 else ""
        return f"* {tag[5:]} {name}" if tag.startswith("OUR__") else f"{tag[5:]} {name}"
    Phylo.draw(tree, axes=ax, label_func=label_func, do_show=False,
               label_colors=lambda n: "red" if n and n.startswith("*") else "black")
    ax.set_title(treefile.stem.replace(".rooted", ""))
    fig.tight_layout()
    fig.savefig(TREES / f"{treefile.stem.replace('.rooted.treefile','')}.rendered.pdf")
    plt.close(fig)
    print(f"rendered {treefile.stem}")
PY
```

## Troubleshooting

- **`efetch: command not found`** — your conda env isn't activated, or
  `entrez-direct` didn't install. Re-check Step 1.
- **`07c` reports several `FAIL`s** — almost always a transient NCBI rate
  limit or timeout; just re-run the script. If a *specific* accession always
  fails, check it isn't deprecated/replaced on NCBI (search the accession
  directly at ncbi.nlm.nih.gov).
- **Slurm job fails immediately with an account/partition error** — edit
  `#SBATCH --account=` and `#SBATCH --qos=` in `scripts/07e_align_tree.slurm`
  to match your own ARC allocation.
- **IQ-TREE runs but `07f`'s validation prints "DOES NOT MATCH"** — don't
  assume your pipeline is broken. Read the printed MRCA leaf list: a few
  "extra" taxa pulled into the binarnavirus clade *is* expected and correct
  if they're the paper's own named non-*Botrytis* relatives (see the comment
  in `07f_validate_and_report.py` for exactly which ones) — only a result
  that pulls in Matryoshka RNA virus or a true narnavirus is a real fail.

## What to hand in / discuss

- The printed output of `07f_validate_and_report.py` for all 9 clades.
- One rendered tree figure (narna_levi is the most interesting — it's the
  one with the binarnavirus test case).
- A short paragraph: did your binarnavirus test PASS? If any clade's tree
  looks different from what you'd expect, what would you check first before
  concluding the pipeline (vs. the biology) is at fault?
