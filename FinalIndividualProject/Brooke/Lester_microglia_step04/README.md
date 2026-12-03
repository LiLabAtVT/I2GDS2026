# Microglia scRNA-seq, step 04: clustering and the main tSNE map

Brooke A. Lester, I2GDS final project. Full pipeline (steps 00-08):
https://github.com/brookealester/microglia-scrnaseq-replication

## Contents

1. [What this step does](#what-this-step-does)
2. [Requirements](#requirements)
3. [Setup](#setup)
4. [Run](#run)
5. [Outputs](#outputs)
6. [Expected results and how to check yours](#expected-results-and-how-to-check-yours)
7. [Parameters and why they were chosen](#parameters-and-why-they-were-chosen)
8. [If your numbers differ](#if-your-numbers-differ)

## What this step does

The project replicates Figure 1 of Hammond, T. R. et al. (2019). Single-cell RNA sequencing of microglia
throughout the mouse lifespan and in the injured brain reveals complex cell-state changes. *Immunity*,
50(1), 253-271. https://doi.org/10.1016/j.immuni.2018.11.004 (data: GEO GSE121654, 41 mice from E14.5 to
18 months plus a white-matter injury model).

Where step 04 sits in the full pipeline (this folder contains step 04 only):

```mermaid
flowchart LR
    S1["01 Download<br/>41 GEO count matrices"] --> S2["02 Merge + QC<br/>80,356 cells"]
    S2 --> S3["03 Remove<br/>non-microglia"]
    S3 --> S4["04 Clusters +<br/>tSNE map"]
    S4 --> S5["05 Marker genes,<br/>match paper clusters"]
    S5 --> S6["06 Figure 1<br/>panels"]
    S5 --> S7["07 Cluster proportions<br/>by age (Fig 1D)"]
    S7 --> S8["08 Template for<br/>Sham vs mild TBI"]
    style S4 fill:#861F41,color:#ffffff,stroke:#861F41
```

Steps 01-03 (download, QC, removing non-microglial cells) produce the input for this step: 77,915
microglia and monocytes/macrophages from 41 mice. **Step 04 normalizes the counts, picks variable genes,
reduces them to 40 principal components, clusters the cells, and draws the tSNE map** (the paper's Fig 1B).

```mermaid
flowchart LR
    A["03_microglia_monomac.rds<br/>77,915 cells x 15,423 genes"] --> B["Normalize<br/>log(UMI/total x 10,000 + 1)"]
    B --> C["2,000 variable genes<br/>technical genes excluded"]
    C --> D["PCA<br/>40 PCs"]
    D --> E["Louvain clusters<br/>resolution 0.8"]
    D --> F["tSNE + UMAP"]
    E --> G["Silhouette scores,<br/>figures, tables"]
    F --> G
    G --> H["04c: compare with<br/>reference run"]
```

The paper used independent component analysis (ICA) and removed batch-related components by hand. This
pipeline uses Seurat's standard PCA + Louvain workflow instead, so the target is the same biology, not the
paper's exact numbers. **The reference run in `reference_results/04_round2/` is what your run should match.**

## Requirements

| | |
|---|---|
| Operating system | Windows (tested on Windows 11). macOS/Linux should work but are untested |
| R | **4.6.1** (other 4.6.x likely fine; Bioconductor 3.23 needs R 4.6) |
| Memory | 16 GB RAM recommended (tested on a 15 GB laptop) |
| Disk | ~3 GB (packages + one 390 MB result object) |
| Time | package setup: 10-20 min the first time (~200 downloads); step 04: **~20 min** (the tSNE alone is ~14 min) |
| Input | `03_microglia_monomac.rds`, 176 MB (see Setup) |

All R packages and their exact versions are listed in `renv.lock` (Seurat 6.0.0, SeuratObject 5.4.0,
data.table 1.18.6.1, ggplot2 4.0.3, ggrastr 1.0.2, among ~200). No Rtools or compiler is needed.

## Setup

Overview of what you will do (details below):

```mermaid
flowchart TD
    A["1. Get this folder<br/>(clone or download ZIP)"] --> B["2. Download the input from ARC<br/>03_microglia_monomac.rds, 176 MB"]
    B --> C["3. Put it in MicrogliaSingleCell_work/<br/>next to this folder"]
    C --> D{"MD5 matches?"}
    D -- no --> B
    D -- yes --> E["4. Install packages<br/>00b_restore_from_snapshot.R"]
    E --> F["Run step 04<br/>~20 min"]
    F --> G["Run 04c<br/>compare with reference"]
    G --> H{"All checks 'same'?"}
    H -- yes --> I["Reproduced"]
    H -- no --> J["See 'If your numbers differ'"]
```

**1. Get this folder.** Clone the class repository, or download it as a ZIP and unzip it. Keep the folder
structure as it is:

```
Lester_microglia_step04/
├── .Rprofile                   switches on renv when R starts in this folder
├── renv.lock                   exact package versions
├── renv/                       renv's setup files
├── docs/                       example output of the comparison script
├── scripts/
│   ├── _helpers.R              shared settings (work folder, colors, figure saving)
│   ├── 00b_restore_from_snapshot.R   installs the packages
│   ├── 04_round2_harmony_tsne.R      step 04
│   └── 04c_compare_to_reference.R    compares your run with the reference
└── reference_results/04_round2/      my run, for comparison
```

**2. Get the input file.** It is too large for GitHub (176 MB), so it is on ARC:

```
/projects/intro2gds/I2GDS2026/Team2/microglia_step04_input/03_microglia_monomac.rds
```

Easiest on Windows: log in to ARC OnDemand (https://ood.arc.vt.edu), choose **Files > Home Directory**,
click **Go To...**, paste `/projects/intro2gds/I2GDS2026/Team2/microglia_step04_input`, then select the file
and click **Download**. Or from PowerShell (replace `<PID>` with your VT username):

```powershell
scp <PID>@tinkercliffs1.arc.vt.edu:/projects/intro2gds/I2GDS2026/Team2/microglia_step04_input/03_microglia_monomac.rds .
```

**3. Put the input in the work folder.** Make a folder called `MicrogliaSingleCell_work` **next to**
`Lester_microglia_step04` (same parent folder, not inside it) and put the file there:

```
parent folder/
├── Lester_microglia_step04/
└── MicrogliaSingleCell_work/
    └── 03_microglia_monomac.rds
```

To use another location, set `MICROGLIA_WORK_DIR` (for example a line
`MICROGLIA_WORK_DIR=C:/data/microglia_work` in a file called `.Renviron` in this folder).

Optional check that the download is complete (PowerShell, in the work folder):

```powershell
Get-FileHash 03_microglia_monomac.rds -Algorithm MD5
# expected: CA52712ECCAB449B65753EE22A7C7212
```

**4. Install the packages.** Open PowerShell **in `Lester_microglia_step04`** (in File Explorer, type
`powershell` in the address bar and press Enter) and run:

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" scripts/00b_restore_from_snapshot.R
```

The first time, renv installs itself, then the packages. It ends by printing `RESTORE DONE` and the
versions of Seurat (6.0.0), harmony, scDblFinder, DESeq2 and speckle. Why a separate script instead of
`renv::restore()`: CRAN only keeps Windows binaries of the newest version of each package, so an older
pinned version would need compiling. The script takes the same versions as ready-made binaries from Posit
Package Manager's archive of CRAN on 2026-11-10, the date of the lock file.

## Run

From the same PowerShell window:

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" scripts/04_round2_harmony_tsne.R
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" scripts/04c_compare_to_reference.R
```

Step 04 prints a time stamp after each stage, for example:

```
Input MD5: ca52712eccab449b65753ee22a7c7212
Loaded 77,915 cells x 15,423 genes
[14:02:11] loaded step 03 output (0.1 min since start)
Excluded 163 technical genes from the variable genes (126 were in the original top 2000)
[14:02:52] normalised, scaled, PCA (0.7 min since start)
[14:05:47] clusters + UMAP (3.6 min since start)
[14:19:31] tSNE (17.4 min since start)
...
```

Re-running skips everything before the tSNE (it saves a checkpoint, `04_round2_pre_tsne.rds`, in the work
folder). Delete that file to start from scratch.

## Outputs

Everything goes to `results/04_round2/` (PNG in `png/`, PDF in `pdf/`). The same files from my run are in
`reference_results/04_round2/`.

| File | Contents |
|---|---|
| `key_results.csv` | Cells, genes, variable genes, technical genes excluded, clusters, silhouette scores |
| `cluster_summary.csv` | Per cluster: cells, % 10x v1 chemistry, number of mice, main condition, % of each condition |
| `silhouette_scores.csv` | How well cells group by cluster, chemistry, condition and mouse |
| `technical_genes_excluded_from_HVG.csv` | The 163 excluded genes and their category |
| `variable_genes.txt`, `cells_cluster_tsne.csv.gz` | Variable genes; cluster and tSNE position of every cell (for the comparison) |
| `stage_times.csv`, `checks.txt`, `sessionInfo.txt` | Run time per stage, summary, package versions |
| `png/tSNE_clusters.png` | **The main result:** tSNE colored by cluster (compare Fig 1B) |
| `png/tSNE_by_condition.png` | tSNE split by age/condition (compare Fig 1C) |
| `png/tSNE_paper_marker_genes.png` | The paper's state genes on the tSNE (compare Fig 1E-G) |
| `png/maps_by_condition_and_chemistry.png`, `png/UMAP_clusters.png`, `png/Silhouette_scores.png` | Supporting maps and scores |
| `comparison_to_reference.csv`, `png/tSNE_yours_vs_reference.png` | Written by 04c: your numbers next to mine |

### Example output (reference run)

| tSNE colored by cluster | The paper's state genes |
|---|---|
| ![tSNE clusters](reference_results/04_round2/png/tSNE_clusters.png) | ![Marker genes](reference_results/04_round2/png/tSNE_paper_marker_genes.png) |

![tSNE by condition](reference_results/04_round2/png/tSNE_by_condition.png)

What to look for: young cells (E14.5, P4/P5) and adult cells occupy different halves of the map;
injured white matter (LPC) concentrates in one cluster; dividing-cell genes (Rrm2, Ube2c, Cenpa) and Spp1
mark distinct young groups; F13a1 marks the small monocyte/macrophage islands.

## Expected results and how to check yours

`04c_compare_to_reference.R` prints a table like this one and saves it as `comparison_to_reference.csv`:

| Check | Reference value |
|---|---|
| Cells | 77,915 |
| Genes | 15,423 |
| Variable genes / technical genes excluded | 2,000 / 163 |
| **Clusters** | **15** (13 microglial + 2 monocyte/macrophage) |
| Silhouette by cluster / 10x chemistry / condition / mouse | 0.060 / 0.250 / -0.031 / -0.075 |
| Cells per cluster (0 to 14) | 22,893; 8,578; 8,374; 7,082; 5,211; 5,000; 4,571; 3,289; 3,137; 2,762; 2,543; 2,057; 1,043; 781; 594 |
| Adjusted Rand index of cell clusters | 1 (identical) |

With the same input, code, seeds and package versions, all of these should match exactly. The tSNE
picture can still shift slightly between computers (floating-point differences in the tSNE optimization)
without changing the clusters; the side-by-side plot from 04c shows this.

**Tested:** a fresh copy of this folder (new package install, no checkpoint, run from scratch) matched the
reference on all 30 checks, including every cell's cluster (ARI = 1) and the tSNE coordinates
(`docs/example_04c_comparison_to_reference.csv`). The 04c plot from that test:

![04c example: your tSNE next to the reference](docs/example_04c_tSNE_yours_vs_reference.png)

Each point is colored by its cluster in the reference run, so matching colors in the same places means the
cells were clustered and placed the same way.

How these compare with the paper: 77,915 vs 76,149 cells; 15 vs "13 clusters + Mono/Mac"; the paper's
state genes mark the matching clusters (for example Spp1 42-fold in our cluster 7 vs 57-fold in the
paper's cluster 4). Details are in the full pipeline's README.

## Parameters and why they were chosen

The two settings that change the result most, `EXCLUDE_TECH` and `BATCH`, were chosen by running the
alternatives and checking them against the paper:

```mermaid
flowchart TD
    A["All genes, no batch correction"] --> B["19 clusters (paper: 13 + Mono/Mac)"]
    B --> C["Marker genes of the extra clusters"]
    C --> D["Gm/ribosomal pseudogenes =<br/>paper's removed batch components (Fig S2D)"]
    C --> E["Xist/Tsix = female mice only"]
    C --> F["Fos/Egr1/Hspa1a =<br/>dissociation stress"]
    D --> G["Exclude these technical genes<br/>from the variable genes"]
    E --> G
    F --> G
    G --> H["15 clusters = 13 microglial + 2 Mono/Mac"]
    A --> I["Also tried: Harmony,<br/>batch = mouse"]
    I --> J["Ages and injury samples blended;<br/>10x v1/v2 split remained"]
    J --> K["Main run: no batch correction"]
    H --> L["Final step 04"]
    K --> L
```

| Setting (top of `scripts/04_round2_harmony_tsne.R`) | Value | Why |
|---|---|---|
| Normalization | `LogNormalize`, scale factor 10,000 | Paper's formula: log(UMI/total x 10,000 + 1) |
| `N_HVG` | 2,000 | Seurat's standard number of variable genes |
| `EXCLUDE_TECH` | `TRUE` | Without it, extra clusters formed on sex genes (Xist/Tsix), predicted/ribosomal pseudogenes and dissociation-stress genes (Fos, Egr1, Hspa1a). The pseudogene ones match the batch components the paper removed by hand (its Fig S2D). The genes stay in the data for plots |
| `N_PCS` | 40 | Paper used 40 components in this round |
| `RES` | 0.8 | Paper's clustering resolution |
| `BATCH` | `"none"` | 10x chemistry and age are confounded (all young mice were 10x v1). Correcting by mouse with Harmony blended the ages and the injury samples together but left the chemistry split, so the main run has no batch correction. `"harmony"` reproduces that comparison |
| tSNE | `seed.use = 2019`, `num_threads = 1` | Same map on every run; multi-threaded tSNE is faster but not identical between runs |
| Seeds | 2019 for clustering, UMAP, tSNE; 1-3 for the silhouette subsamples | Reproducible results |

## If your numbers differ

- **Input MD5 differs:** the download is incomplete; download it again.
- **Different package versions** (check `results/04_round2/sessionInfo.txt` against the reference's): run
  `scripts/00b_restore_from_snapshot.R` again from this folder, and make sure R starts in this folder so
  `.Rprofile` switches renv on.
- **Only the tSNE correlation differs, clusters identical:** expected small floating-point differences.
- **Out of memory:** close other programs; 16 GB RAM is recommended.
- Please note anything that differs in your peer evaluation; it tells me how portable the pipeline is.
