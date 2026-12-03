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
   - [Regenerating the frozen snapshot (owner only)](#regenerating-the-frozen-snapshot-owner-only)
6. [Input](#6-input)
7. [Output](#7-output)
8. [Key parameters](#8-key-parameters)
9. [Expected results](#9-expected-results)
   - [If your numbers differ](#if-your-numbers-differ)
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

**Shaded （Orange) steps = what peer reviewers run** (`aim1_module.qmd`).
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
│   ├── frozen_download_log.txt  <- log of the owner's download run
│   └── frozen/                  <- frozen GenBank snapshot (input, do not edit)
│       ├── accessions.csv       <- every record used + retrieval date
│       ├── raw_12S.fasta
│       └── raw_COI.fasta
├── scripts/
│   └── 01_download_genbank.R    <- step 2, run once by the owner (needs internet)
├── tests/                       <- synthetic test with known answers (see tests/README_tests.md)
├── example_output/
│   ├── my_report.html           <- my rendered report: compare yours to this
│   ├── step_counts.csv          <- my record counts at each step
│   └── amplicon_length_summary.csv
└── results/                     <- created when you render
```

## 4. Installation

**Requirements**

| Software | Version tested | Get it |
|---|---|---|
| R | 4.5.2 | https://cloud.r-project.org (on ARC: `module load R/4.5.2-gfbf-2025b`) |
| Quarto | 1.11.9 | https://quarto.org/docs/get-started/ (bundled with recent RStudio) |
| Git | any | https://git-scm.com (optional: you can download the ZIP instead) |

**R packages:** run once in R. Packages install into **your own** R library, so
every peer needs to run this once, even on ARC:

```r
install.packages(c("dplyr", "tidyr", "readr", "ggplot2", "knitr", "rmarkdown"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("Biostrings")
# Only needed for the owner's download step, not for peer review:
install.packages("rentrez")
```

**On VT ARC (Tinkercliffs):** load this exact R version in every new shell,
before installing packages and before rendering:

```bash
module load R/4.5.2-gfbf-2025b
```

Packages are built for the R version they were installed with. If you install
them under a different R module (for example `R/4.4.2`), R 4.5.2 will not find
them, and the reverse is also true.

**Quarto on ARC:** there is no Quarto module on Tinkercliffs. Either:

- use **RStudio OnDemand** (ood.arc.vt.edu), which includes Quarto: open
  `aim1_module.qmd` → click **Render**; or
- install Quarto in your home directory (no admin rights needed):

  ```bash
  V=1.11.9
  mkdir -p ~/opt ~/.local/bin
  curl -L -o /tmp/quarto.tar.gz \
    https://github.com/quarto-dev/quarto-cli/releases/download/v$V/quarto-$V-linux-amd64.tar.gz
  tar -xzf /tmp/quarto.tar.gz -C ~/opt
  ln -sfn ~/opt/quarto-$V/bin/quarto ~/.local/bin/quarto
  echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc && source ~/.bashrc
  quarto --version
  ```

## 5. Quick start for peer reviewers

```bash
# 1. Get the class repository and go to this project
git clone https://github.com/LiLabAtVT/I2GDS2026.git
cd I2GDS2026/FinalIndividualProject/Shuang_Yu/aim1-seafood-refdb

# 2. Render the module (runs in under a minute; no internet needed)
module load R/4.5.2-gfbf-2025b      # on ARC only
quarto render aim1_module.qmd

# 3. Compare your results with mine
#    Open aim1_module.html and example_output/my_report.html side by side, or:
Rscript -e 'all.equal(read.csv("results/step_counts.csv"), read.csv("example_output/step_counts.csv"))'
#    TRUE = your numbers reproduce mine exactly
```

**In RStudio instead:** open `aim1_module.qmd` → click **Render**.

**X11 warning:** on ARC, rendering may print
`unable to open connection to X11 display ''`. This is harmless: there is no
screen on a compute node, so R falls back to another graphics device, and the
heatmap still appears in the report.

**Reproduction target (rubric item 4):** your `results/step_counts.csv` should be
identical to `example_output/step_counts.csv`.

## Regenerating the frozen snapshot (owner only)

Peer reviewers do **not** need this step. It needs internet access and replaces
the frozen input, so the numbers will no longer match `example_output/`. Run it
from the project folder:

```bash
module load R/4.5.2-gfbf-2025b
mkdir -p data/frozen        # tee needs the folder to exist before the script creates it
Rscript scripts/01_download_genbank.R 2>&1 | tee data/frozen_download_log.txt
```

**Length limit:** the search terms are limited to sequences of 1–30,000 bp
(`AND 1:30000[SLEN]`). Without it, the 12S search (`12S[All Fields]`) also
matched a 25.6 Mb *Morone saxatilis* genome scaffold (`NW_023339763.1`) whose
annotation mentions 12S, which made `raw_12S.fasta` 26 MB instead of about
400 KB. The 30 kb limit still keeps complete mitogenomes (~16–18 kb), which the
search includes on purpose because they contain both marker regions.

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
| `results/amplicon_length_summary.csv` | amplicon length (shortest, median, longest) by marker × paired/rescued, before the length filter, and how many fall in the allowed range |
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
| `allow_one_primer` | `aim1_module.qmd`, setup | `TRUE` | when no forward + reverse primer pair is found, keep the sequence from just after the forward primer to the end of the record (many GenBank barcodes were submitted with the reverse primer site trimmed off); the length filter then decides whether it is kept | `FALSE` reproduces the strict both-primers result (COI loses most records, e.g. blue crab COI drops to 0 haplotypes) |
| containment merging | `aim1_module.qmd`, curation | always on | within a species × marker, a shorter amplicon that is an exact substring of a longer one is merged into the longer one, keeping all accessions; an amplicon contained in another species' amplicon is flagged as **shared** (not resolved) | exact-string dereplication instead would count the same sequence at different lengths (from rescued records) as separate haplotypes |

## 9. Expected results

From my run of the frozen snapshot (retrieved 2026-12-03); identical to
`example_output/step_counts.csv`. "Primers found" includes the rescued records.

| Species | Marker | Raw | Primers found | Rescued (forward only) | Length OK | No ambiguity | Unique haplotypes |
|---|---|---|---|---|---|---|---|
| *Callinectes sapidus* | 12S | 33 | 0 | 0 | 0 | 0 | 0 |
| *Callinectes sapidus* | COI | 50 | 44 | 44 | 44 | 43 | 21 |
| *Crassostrea virginica* | 12S | 0 | 0 | 0 | 0 | 0 | 0 |
| *Crassostrea virginica* | COI | 50 | 1 | 1 | 0 | 0 | 0 |
| *Micropogonias undulatus* | 12S | 19 | 6 | 0 | 6 | 6 | 1 |
| *Micropogonias undulatus* | COI | 50 | 0 | 0 | 0 | 0 | 0 |
| *Morone saxatilis* | 12S | 22 | 11 | 0 | 10 | 10 | 2 |
| *Morone saxatilis* | COI | 38 | 35 | 26 | 35 | 34 | 1 |
| *Paralichthys dentatus* | 12S | 18 | 9 | 0 | 9 | 8 | 1 |
| *Paralichthys dentatus* | COI | 27 | 25 | 17 | 24 | 23 | 4 |

Amplicon lengths before the length filter (`example_output/amplicon_length_summary.csv`):

| Marker | Type | n | Shortest (bp) | Median (bp) | Longest (bp) | In allowed range |
|---|---|---|---|---|---|---|
| 12S | paired | 26 | 139 | 170 | 172 | 25 |
| COI | paired | 17 | 313 | 313 | 313 | 17 |
| COI | rescued | 88 | 179 | 310 | 318 | 86 |

No haplotype is shared between species, so every species with at least one
haplotype is resolved by that marker.

**Notes on the gaps:**
- ***Callinectes* 12S = 0:** MiFish was designed for fishes, so the primers do not match the crab sequences. This is an expected result, not a bug.
- ***Crassostrea* and *Micropogonias* COI = 0:** they fail at the forward primer mlCOIintF, which matches with more than 2 mismatches (above `max_mismatch`). All 50 *Micropogonias* records need 3 mismatches; 49 of 50 *Crassostrea* records need 3–5. The one *Crassostrea* record that matched was rescued, then removed by the length filter.
- ***Crassostrea* 12S = 0 records:** the download search missed the eastern oyster mitogenome AY905542.2, which does exist in GenBank (see section 10, check 6). Even with it included, MiFish primers would most likely not match a mollusk, so the 12S gap for oyster would remain.
- **Counts are a lower bound:** at most 50 records were downloaded per species × marker (`cap`), so species with more records in GenBank (e.g. 1,175 COI records for blue crab) may have more haplotypes than shown here.

### If your numbers differ

| Symptom | Likely cause | Fix |
|---|---|---|
| `there is no package called 'Biostrings'` (or another package), although you installed it | wrong R module: packages were installed under a different R version | `module load R/4.5.2-gfbf-2025b`, then reinstall the packages once (section 4) |
| `quarto: command not found` | Quarto is not installed or not on your `PATH` (there is no Quarto module on Tinkercliffs) | use RStudio OnDemand, or install Quarto in your home directory (section 4) |
| error reading `data/frozen/raw_12S.fasta` or `accessions.csv` | `data/frozen/` is missing (incomplete clone or ZIP, or render run from the wrong folder) | run from `I2GDS2026/FinalIndividualProject/Shuang_Yu/aim1-seafood-refdb`; check that `data/frozen/` has three files |
| `all.equal()` is not `TRUE`, with small differences | different package versions (tested: R 4.5.2, Biostrings 2.78.0, dplyr 1.2.1, tidyr 1.3.2, readr 2.2.0, ggplot2 4.0.4, knitr 1.51, rmarkdown 2.30) | compare with the session info at the end of `example_output/my_report.html`; report the difference in your review |

## 10. Validation and verification of AI-generated code

Parts of this code were drafted with AI assistance (Claude / Claude Code). I verified
the pipeline with independent sources (original papers, the NCBI website) and with
tests whose correct answers I knew in advance.

| # | What was checked | How (non-AI source or test) | Result |
|---|---|---|---|
| 1 | Primer sequences | Compared all four primers in `data/primers.csv` letter by letter with the original papers: MiFish-U-F/R with Miya et al. (2015), mlCOIintF with Leray et al. (2013), jgHCO2198 with Geller et al. (2013) | **Identical.** The published MiFish primers include an Illumina adapter and six random bases (`NNNNNN`) at the 5′ end; only the gene-specific part after them belongs in in-silico PCR, and that part matches exactly. |
| 2 | In-silico PCR and curation logic | Synthetic test (`tests/`) with known answers: correct amplicon, duplicate, reverse strand, too short, no primer site, one amplicon shared by two species, forward-primer-only record | **Passes** (`all.equal()` returns `TRUE` against `tests/expected_step_counts.csv`). |
| 3 | Download: genome scaffold | Checked file sizes after the first download: `raw_12S.fasta` was 26 MB | One record was a 25.6 Mb *Morone saxatilis* genome scaffold (`NW_023339763.1`) that matched "12S" in its annotation. **Fixed** by limiting sequence length to 1–30,000 bp (`1:30000[SLEN]`), which keeps mitogenomes (~17 kb). File dropped to 417 KB. |
| 4 | Zero COI references | Counted primer matches in the raw records | The reverse primer matched almost only complete mitogenomes: most GenBank COI barcodes end at the reverse-primer site, likely because submitters trimmed primers off. **Added a rescue step** (`allow_one_primer`). Check: rescued COI amplicons have a median length of 310 bp, close to the 313 bp target reported by Leray et al. (2013); paired amplicons are exactly 313 bp. |
| 5 | Amplicon length table | Consistency check of the summary table | The first version reported all 88 rescued fragments "in range" although the shortest was 179 bp. Cause: a summary column had the same name as the length-limit column and overwrote it. **Fixed**; corrected result: 86 of 88 in range. |
| 6 | Download completeness (oyster 12S) | Manual search on the NCBI Nucleotide website (Dec 3, 2026) | The script found 0 *Crassostrea virginica* 12S records, but the website shows a complete mitogenome, **AY905542.2** (17,244 bp; Milbury & Gaffney 2005). NCBI's "Search details" showed that `"mitochondrion, complete genome"[Title]` was **silently dropped** ("Quoted phrase not found"), so the search was effectively `12S[All Fields]` only. Mollusk mitogenomes often label 12S as "s-rRNA", so this record was missed. **Planned fix:** replace the phrase with `(mitochondrion[filter] AND complete[Title] AND genome[Title])`, check "Search details" on the website before using it, then regenerate the snapshot. Expected effect on this module's results: none, because MiFish primers are fish-specific. |
| 7 | Biological sense | Compared results with how the primers were designed | Blue crab and oyster have no 12S amplicons, as expected for fish-specific MiFish primers. Oyster and Atlantic croaker have no COI amplicons because the forward primer mlCOIintF differs from their sequences by more than 2 bases: a real primer-coverage limitation, not a code error. |

**Lesson:** checks 3, 5 and 6 found problems in code that ran without any errors.
Running successfully is not the same as being correct.

## 11. References

- Miya M. et al. (2015) MiFish, a set of universal PCR primers for metabarcoding environmental DNA from fishes. *Royal Society Open Science* 2:150088. https://doi.org/10.1098/rsos.150088
- Leray M. et al. (2013) A new versatile primer set targeting a short fragment of the mitochondrial COI region for metabarcoding metazoan diversity. *Frontiers in Zoology* 10:34.
- Geller J. et al. (2013) Redesign of PCR primers for mitochondrial cytochrome c oxidase subunit I for marine invertebrates. *Molecular Ecology Resources* 13:851–861.
- Callahan B.J. et al. (2016) DADA2: high-resolution sample inference from Illumina amplicon data. *Nature Methods* 13:581–583. https://doi.org/10.1038/nmeth.3869
- Pagès H. et al. Biostrings: efficient manipulation of biological strings. Bioconductor. https://bioconductor.org/packages/Biostrings
- Winter D.J. (2017) rentrez: an R package for the NCBI eUtils API. *The R Journal* 9:520–526.
