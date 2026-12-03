# Virginia Seafood DNA Reference Database: Aim 1 Peer-Review Module

**Author:** Shuang Yu · Food Science & Technology, Virginia Tech
**Course:** ALS 5224 Intro to Genomic Data Science, Final Individual Project
**Thesis link:** Aim 1 of my PhD (curated COI / 12S / 16S reference database for Virginia seafood species)

---

## Contents

1. [Biological question](#1-biological-question)
2. [Pipeline overview](#2-pipeline-overview)
3. [Repository structure](#3-repository-structure)
4. [Installation](#4-installation)
5. [Quick start for peer reviewers](#5-quick-start-for-peer-reviewers)
6. [Input](#6-input)
7. [Output](#7-output)
8. [Key parameters](#8-key-parameters)
9. [Expected results](#9-expected-results)
10. [Validation and verification of AI-generated code](#10-validation-and-verification-of-ai-generated-code)
11. [References](#11-references)

---

## 1. Biological question

eDNA metabarcoding identifies species from DNA in water, sediment or a seafood
product. A sequencing read only gets a species name **if a matching reference
sequence exists** in the database. Missing or mislabeled references leave reads
unassigned or assign them to the wrong species.

**Question:** for Virginia seafood species, how complete and how reliable are
the public reference sequences for the metabarcoding markers 12S (MiFish) and
COI, and can each marker tell the species apart?

This module tests the pipeline on **5 species × 2 markers**:

| Species | Common name | Group |
|---|---|---|
| *Callinectes sapidus* | blue crab | crustacean |
| *Crassostrea virginica* | eastern oyster | mollusk |
| *Morone saxatilis* | striped bass | fish |
| *Paralichthys dentatus* | summer flounder | fish |
| *Micropogonias undulatus* | Atlantic croaker | fish |

## 2. Pipeline overview

```mermaid
flowchart LR
    A[1. Species list<br>data/species.csv] --> B[2. Retrieve<br>GenBank via rentrez<br><i>owner only, frozen</i>]
    B --> C[3. In-silico PCR<br>cut out primer region]
    C --> D[4. Curate<br>length, ambiguity,<br>dereplicate, flag]
    D --> E[5. Evaluate<br>counts, heatmap,<br>resolution]
    style C fill:#FCE9DA,stroke:#E5751F
    style D fill:#FCE9DA,stroke:#E5751F
    style E fill:#FCE9DA,stroke:#E5751F
```

**Shaded steps = what peer reviewers run** (`aim1_module.qmd`).
Step 2 (download) was run once by me; its output is frozen in `data/frozen/`
so that everyone works from identical input.

## 3. Repository structure

```
aim1-seafood-refdb/
├── README.md                    <- this file
├── aim1_module.qmd              <- THE MODULE: render this (steps 3-5)
├── data/
│   ├── species.csv              <- species list (input)
│   ├── primers.csv              <- primer sequences + expected amplicon lengths
│   └── frozen/                  <- frozen GenBank snapshot (input, do not edit)
│       ├── accessions.csv       <- every record used + retrieval date
│       ├── raw_12S.fasta
│       └── raw_COI.fasta
├── scripts/
│   └── 01_download_genbank.R    <- step 2, run once by the owner (needs internet)
├── example_output/
│   ├── my_report.html           <- my rendered report: compare yours to this
│   └── step_counts.csv          <- my record counts at each step
└── results/                     <- created when you render
```

## 4. Installation

**Requirements**

| Software | Version tested | Get it |
|---|---|---|
| R | ≥ 4.3 | https://cloud.r-project.org |
| Quarto | ≥ 1.4 | https://quarto.org/docs/get-started/ (bundled with recent RStudio) |
| Git | any | https://git-scm.com (optional: you can download the ZIP instead) |

**R packages:** run once in R:

```r
install.packages(c("dplyr", "tidyr", "readr", "ggplot2", "knitr", "rmarkdown"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("Biostrings")
# Only needed for the owner's download step, not for peer review:
install.packages("rentrez")
```

**On VT ARC:** load R and Quarto modules first (names may differ; check with `module spider R`):

```bash
module load R
module load Quarto      # if not available, use RStudio OnDemand, which includes Quarto
```

## 5. Quick start for peer reviewers

```bash
# 1. Get the repository
git clone https://github.com/<USERNAME>/aim1-seafood-refdb.git
cd aim1-seafood-refdb

# 2. Render the module (runs in under a minute; no internet needed)
quarto render aim1_module.qmd

# 3. Compare your results with mine
#    Open aim1_module.html and example_output/my_report.html side by side, or:
Rscript -e 'all.equal(read.csv("results/step_counts.csv"), read.csv("example_output/step_counts.csv"))'
#    TRUE = your numbers reproduce mine exactly
```

**In RStudio instead:** open `aim1_module.qmd` → click **Render**.

**Reproduction target (rubric item 4):** your `results/step_counts.csv` should be
identical to `example_output/step_counts.csv`.

## 6. Input

| File | Format | Content |
|---|---|---|
| `data/species.csv` | CSV | `species`, `common_name`, `group` |
| `data/primers.csv` | CSV | per marker: forward/reverse primer (5'→3', IUPAC codes), allowed amplicon length range, source paper |
| `data/frozen/accessions.csv` | CSV | every GenBank record used: accession, organism, title, length, total hits in GenBank, **retrieval date** |
| `data/frozen/raw_<marker>.fasta` | FASTA | raw sequences; header `>accession|Genus_species|marker` |

Primers used:

| Marker | Forward (5'→3') | Reverse (5'→3') | Target length |
|---|---|---|---|
| 12S (MiFish-U) | `GTCGGTAAAACTCGTGCCAGC` | `CATAGTGGGGTATCTAATCCCAGTTTG` | 163–185 bp (Miya et al. 2015) |
| COI (Leray) | `GGWACWGGWTGAACWGTWTAYCCYCC` (mlCOIintF) | `TAIACYTCIGGRTGICCRAARAAYCA` (jgHCO2198) | ~313 bp |

## 7. Output

| File | Content |
|---|---|
| `aim1_module.html` | full report with code, tables and figure |
| `results/step_counts.csv` | records remaining after each step, per species × marker (**the table to compare**) |
| `results/coverage_heatmap.png` | unique haplotypes per species × marker; 0 = gap |
| `results/curated_12S.fasta`, `results/curated_COI.fasta` | curated reference sequences, header `>accession Genus species` (readable by DADA2 `assignSpecies()`) |

Example of the curated FASTA format:

```
>MN000000.1 Morone saxatilis
CACCGCGGTTATACGAGAGGCCCAAGTTGATAGACATCGGCGTAAAGAGTGG...
```

## 8. Key parameters

| Parameter | Where | Value | What it does | If you change it |
|---|---|---|---|---|
| `max_mismatch` | `aim1_module.qmd`, setup | 2 | mismatches allowed when matching each primer | lower → misses real sequences with small primer-site variation; higher → may accept non-target matches |
| `min_len` / `max_len` | `data/primers.csv` | 12S: 140–200; COI: 280–340 | allowed amplicon length | narrower → drops variants with indels; wider → keeps partial or off-target fragments |
| `max_ambig` | `aim1_module.qmd`, setup | 0 | ambiguous bases (N, R, Y…) allowed | higher → keeps lower-quality sequences that can match several species |
| `cap` | `scripts/01_download_genbank.R` | 50 | max records downloaded per species × marker | higher → more complete but slower; the cap can miss rare haplotypes of well-studied species |
| inosine handling | `clean_primer()` | I → N | jgHCO2198 contains inosine (I), which pairs with any base | without this, the COI reverse primer cannot match |

## 9. Expected results

*(Filled in from my run of the frozen snapshot; see `example_output/`.)*

| Species | Marker | Raw | Primers found | Length OK | No ambiguity | Unique haplotypes |
|---|---|---|---|---|---|---|
| TODO after download | | | | | | |

**Biological expectations to check against:**
- MiFish 12S was designed for fishes, so crab and oyster should have **no or few 12S amplicons**. A 0 there is an expected result, not a bug.
- COI should work across fish, crustaceans and mollusks.

## 10. Validation and verification of AI-generated code

Parts of this code were drafted with AI assistance (Claude). I verified the
following independently:

| What was checked | How (non-AI source or test) | Result |
|---|---|---|
| Primer sequences | Compared with the original papers (Miya et al. 2015; Leray et al. 2013; Geller et al. 2013) | TODO |
| In-silico PCR logic | Synthetic test sequences with known answers (good, reverse-strand, too-short, no-primer, shared between species) | TODO |
| Amplicon lengths | Compared real amplicon lengths with the published target lengths | TODO |
| Download counts | Searched one species manually on the NCBI website and compared the hit count with `accessions.csv` | TODO |
| Biological sense | Invertebrates fail MiFish 12S, as expected from the primer design | TODO |

## 11. References

- Miya M. et al. (2015) MiFish, a set of universal PCR primers for metabarcoding environmental DNA from fishes. *Royal Society Open Science* 2:150088. https://doi.org/10.1098/rsos.150088
- Leray M. et al. (2013) A new versatile primer set targeting a short fragment of the mitochondrial COI region for metabarcoding metazoan diversity. *Frontiers in Zoology* 10:34.
- Geller J. et al. (2013) Redesign of PCR primers for mitochondrial cytochrome c oxidase subunit I for marine invertebrates. *Molecular Ecology Resources* 13:851–861.
- Callahan B.J. et al. (2016) DADA2: high-resolution sample inference from Illumina amplicon data. *Nature Methods* 13:581–583. https://doi.org/10.1038/nmeth.3869
- Pagès H. et al. Biostrings: efficient manipulation of biological strings. Bioconductor. https://bioconductor.org/packages/Biostrings
- Winter D.J. (2017) rentrez: an R package for the NCBI eUtils API. *The R Journal* 9:520–526.
