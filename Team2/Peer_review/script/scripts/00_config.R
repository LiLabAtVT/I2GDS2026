# Shared settings for the peer-review analysis.
# All paths are relative to the peer_review/ folder, so run every script from there:
#   cd peer_review && Rscript scripts/01_sample_qc.R
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(data.table)
})

COUNTS <- "input/chestnut_gene_counts.txt"   # featureCounts output, 27,754 genes x 90 samples
META   <- "input/host_star_manifest.tsv"     # one row per sample (genotype, time, treatment, ...)
OUT    <- "results"
dir.create(OUT, showWarnings = FALSE)

# Test mode: TEST=1 runs on 2,000 random genes so the whole pipeline finishes in minutes.
# Numbers will NOT match expected/ in test mode; it only checks that the code runs.
TEST <- Sys.getenv("TEST", "0") == "1"

GENOTYPES     <- c("Am", "CH", "F1")                 # Am (susceptible) is the reference
TIMES_ALL     <- c("6h", "24h", "4d", "11d", "30d")
TIMES_PRIMARY <- c("6h", "24h", "4d", "11d")         # 30d has only 1-2 inoculated trees left
MIN_ASSIGNED  <- 2e6       # samples with < 2 M assigned host read pairs are excluded
OUTLIERS      <- "QP020"   # CH 24h control; correlation with its group 0.50 (see 01 output)
PADJ          <- 0.05      # FDR cut-off
LFC_MIN       <- 1         # |shrunken log2FC| >= 1 (2-fold) counts as a response

GENO_COLS <- c(Am = "#D55E00", CH = "#0072B2", F1 = "#009E73")
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank()))

write_tsv <- function(x, file) fwrite(as.data.frame(x), file, sep = "\t", na = "NA")

# Group label used in the DESeq2 design, e.g. "CH_6h_I" (inoculated) or "CH_6h_C" (control).
group_name <- function(genotype, time, treatment)
  paste(genotype, time, ifelse(treatment == "Inoculated", "I", "C"), sep = "_")

# Contrast vector for a ~0 + group design: Inoculated minus Control for genotype g at time t.
response_contrast <- function(dds, g, t) {
  v <- setNames(numeric(length(resultsNames(dds))), resultsNames(dds))
  v[paste0("group", group_name(g, t, "Inoculated"))] <-  1
  v[paste0("group", group_name(g, t, "Control"))]    <- -1
  stopifnot(sum(v != 0) == 2)   # both groups must exist in the model
  v
}
