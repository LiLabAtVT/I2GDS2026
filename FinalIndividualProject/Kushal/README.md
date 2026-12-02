# GWAS and Population Structure for Fusarium Head Blight (FHB) in Wheat

This repository runs a genome-wide association study (GWAS) for FHB in wheat and checks population structure with a principal component analysis (PCA). The whole analysis is one R script.

The analysis has three parts:

1. **GWAS with rrBLUP**: a mixed-model GWAS using the `GWAS()` function in the `rrBLUP` package.
2. **PCA from the genomic relationship matrix**: a genomic relationship matrix (GRM) is built from the markers and decomposed with singular value decomposition (SVD).
3. **Single-marker regression**: each SNP is tested against the FHB phenotype with a simple linear model, and the p-values are shown in a Manhattan plot.

---

## Requirements

- R (version 4.0 or later)
- R packages:

```r
install.packages(c("rrBLUP", "dplyr", "stringr"))
```

---

## Input data

Put both files in the working directory.

### `Geno_I2GDS.csv`: genotype matrix

| Column | Description |
|---|---|
| `X` (first column) | Line (individual) name |
| One column per SNP | Marker genotype coded **0, 1, 2** (count of one allele) |

SNP names must follow the pattern `S<chromosome>_<position>`, for example `S1A_123456` or `S7D_98765`. The script reads the chromosome (`1A` to `7D`) and the physical position from the name.

### `Pheno_I2GDS.csv`: phenotype table

| Column | Description |
|---|---|
| `line` | Line name, matching the genotype file |
| `fhb` | FHB score (quantitative trait) |

Only lines found in **both** files are kept.

---

## Workflow

### 1. Data processing

- Read the genotype and phenotype files.
- Set line names as row names of the genotype matrix.
- Keep only lines that have both genotype and phenotype data.
- Transpose the genotype matrix so SNPs are rows and lines are columns, and order the columns to match `pheno$line`.
- Keep a copy coded 0/1/2 (`geno_PCA`) for the PCA and the regression.
- Recode the rrBLUP copy to **-1, 0, 1** (`geno - 1`), the coding `rrBLUP` expects.
- Check that the genotype columns match the phenotype line order.
- Split each SNP name into chromosome and position, and add three columns in front of the genotypes (`marker`, `chromosome`, `position`), the layout `rrBLUP::GWAS()` needs.

### 2. GWAS with rrBLUP

```r
gwas_result <- GWAS(pheno = pheno,
                    geno  = final_geno,
                    fixed = NULL,
                    n.PC  = 0,
                    n.core = 2,
                    P3D   = TRUE,
                    plot  = TRUE)
```

- `rrBLUP::GWAS()` fits a mixed model with a marker-based kinship matrix as the random effect, which accounts for relatedness among lines.
- `n.PC = 0`: no principal components are added as fixed effects.
- `P3D = TRUE`: variance components are estimated once and reused for every marker (population parameters previously determined), which is much faster.
- `plot = TRUE`: rrBLUP draws its own Manhattan plot.

### 3. PCA from the genomic relationship matrix

The GRM is built with VanRaden's (2008) first method:

$$
K = \frac{WW^\top}{2\sum_j p_j(1-p_j)}
$$

where `W` is the 0/1/2 marker matrix (lines × SNPs) centered by each SNP's mean, and `p_j` is the allele frequency of SNP `j` (column mean / 2).

```r
M   <- t(geno_PCA)                         # lines x SNPs, coded 0/1/2
W   <- scale(M, scale = FALSE)             # center each SNP
p   <- attributes(W)[["scaled:center"]] / 2
K   <- tcrossprod(W) / (2 * crossprod(p, 1 - p)[[1]])

pca <- svd(K)
UD2 <- pca$u %*% diag(pca$d)               # principal component scores
plot(UD2[, 1], UD2[, 2])                    # PC1 vs PC2
```

Because `K` is symmetric, its SVD is the same as its eigen decomposition. The columns of `U × D` are the principal component scores of the lines. PC1 is plotted against PC2 to look for clusters (subpopulations).

### 4. Single-marker linear regression

The PCA plot showed no clear population structure, so a simple regression was also fit for each SNP:

```r
lm(pheno$fhb ~ Xi)
```

- `Xi` is the 0/1/2 genotype of SNP `i`.
- The p-value of the SNP slope is stored.
- Monomorphic SNPs (one genotype class only) are given p = 1.

This model has no kinship or PC correction. It is reasonable only when the population has little structure, as the PCA suggested here.

### 5. Manhattan plot

- SNPs are ordered by chromosome `1A, 1B, 1D, ..., 7A, 7B, 7D`, with cumulative positions along the x-axis.
- Chromosomes in the same homoeologous group (for example 1A, 1B and 1D) share one color.
- The y-axis is `-log10(p-value)`.
- A red dashed line marks the significance threshold (default `-log10(p) = 4.6`).

```r
manhattan("FHB_pvalue")                              # draw on screen
manhattan("FHB_pvalue", file = "FHB_manhattan.png")  # save a 300 dpi PNG
manhattan("FHB_pvalue", thr = 5)                     # change the threshold
```

A Bonferroni threshold for `m` markers would be `-log10(0.05 / m)`.

---

## How to run

1. Clone the repository. `Geno_I2GDS.csv` and `Pheno_I2GDS.csv` are already in the `Kushal/` folder.
2. Open R or RStudio and set the working directory to `FinalIndividualProject/Kushal`.
3. Run the script:

```r
source("GWAS_PCA.R")
```

---

## Outputs

| Output | Description |
|---|---|
| `gwas_result` | rrBLUP GWAS table (marker, chromosome, position, and `-log10(p)` for FHB) |
| rrBLUP Manhattan plot | Drawn by `GWAS(plot = TRUE)` |
| PCA plot | PC1 vs PC2 from the SVD of the GRM |
| `results` | Data frame of SNP names and regression p-values (`FHB_pvalue`) |
| Regression Manhattan plot | `-log10(p)` across the 21 wheat chromosomes |

---

## Results

The figures are in the [`Results/`](Results) folder.

### Population structure (PCA)

![PCA of the genomic relationship matrix](Results/PCA.png)

PC1 against PC2 from the SVD of the genomic relationship matrix. The lines do not form separate clusters, so no strong population structure is present. That is why a simple regression without PC correction was also used.

### GWAS with rrBLUP

![rrBLUP GWAS Manhattan plot](Results/GWAS_rrBLUP.png)

Manhattan plot from `rrBLUP::GWAS()`, a mixed model with a marker-based kinship matrix.

### GWAS with single-marker regression

![Regression GWAS Manhattan plot](Results/GWAS_regressionMethod.png)

Manhattan plot of `-log10(p)` from the single-SNP linear regression. The red dashed line is the significance threshold (`-log10(p) = 4.6`).

---

## Repository structure

```text
Kushal/
├── GWAS_PCA.R                        # main analysis script
├── Geno_I2GDS.csv                    # genotype data (lines x SNPs, coded 0/1/2)
├── Pheno_I2GDS.csv                   # phenotype data (line, fhb)
├── README.md
└── Results/
    ├── PCA.png                       # PC1 vs PC2
    ├── GWAS_rrBLUP.png               # rrBLUP Manhattan plot
    └── GWAS_regressionMethod.png     # regression Manhattan plot
```

---

## References

- Endelman, J. B. (2011). Ridge regression and other kernels for genomic selection with R package rrBLUP. *The Plant Genome*, 4(3), 250–255.
- VanRaden, P. M. (2008). Efficient methods to compute genomic predictions. *Journal of Dairy Science*, 91(11), 4414–4423.
