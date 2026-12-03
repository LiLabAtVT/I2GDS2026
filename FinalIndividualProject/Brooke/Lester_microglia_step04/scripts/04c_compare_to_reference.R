# =============================================================================
# 04c_compare_to_reference.R
# Compares a run of step 04 (results/04_round2/) with the reference run that
# ships with the repository (reference_results/04_round2/).
#
#   Rscript scripts/04c_compare_to_reference.R
#
# Checks, from simplest to strictest:
#   1. Key numbers: cells, genes, variable genes, technical genes excluded, clusters,
#      silhouette scores (key_results.csv).
#   2. Variable genes: how many of the 2,000 are the same.
#   3. Cluster sizes, cluster by cluster.
#   4. Cell-by-cell cluster agreement: adjusted Rand index (ARI; 1 = identical
#      partition, 0 = no better than chance), and % of cells with the same cluster id.
#   5. tSNE coordinates: correlation per axis. The same code, seed and package versions
#      should give the same map; small numeric differences between computers can move
#      tSNE points slightly without changing the clusters.
# Output: results/04_round2/comparison_to_reference.csv and
#         results/04_round2/png/tSNE_yours_vs_reference.png (+ pdf)
# =============================================================================

source("scripts/_helpers.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrastr) })

mine <- file.path("results", "04_round2")
ref  <- file.path("reference_results", "04_round2")
for (f in c("key_results.csv", "cells_cluster_tsne.csv.gz", "variable_genes.txt"))
  if (!file.exists(file.path(mine, f))) stop("Missing ", file.path(mine, f), ": run step 04 first.", call. = FALSE)
out <- step_dir("04_round2")
TOL_SIL <- 0.005   # silhouette scores are rounded to 3 decimals

rows <- list()
add <- function(check, yours, reference, verdict) {
  rows[[length(rows) + 1]] <<- data.table(check = check, yours = as.character(yours),
                                          reference = as.character(reference), result = verdict)
}

# ---- 1. Key numbers -----------------------------------------------------------------------
k <- merge(fread(file.path(mine, "key_results.csv")), fread(file.path(ref, "key_results.csv")),
           by = "metric", suffixes = c("_yours", "_ref"), all = TRUE, sort = FALSE)
for (i in seq_len(nrow(k))) {
  a <- k$value_yours[i]; b <- k$value_ref[i]
  ok <- if (grepl("^silhouette", k$metric[i])) abs(a - b) <= TOL_SIL else isTRUE(a == b)
  add(k$metric[i], a, b, if (isTRUE(ok)) "same" else "DIFFERENT")
}

# ---- 2. Variable genes ----------------------------------------------------------------------
hv_m <- readLines(file.path(mine, "variable_genes.txt")); hv_r <- readLines(file.path(ref, "variable_genes.txt"))
n_same <- length(intersect(hv_m, hv_r))
add("variable genes in common", n_same, length(hv_r), if (n_same == length(hv_r)) "same" else "DIFFERENT")

# ---- 3 and 4. Cluster sizes and cell-by-cell agreement --------------------------------------
cm <- fread(file.path(mine, "cells_cluster_tsne.csv.gz"), colClasses = list(character = "cluster"))
cr <- fread(file.path(ref,  "cells_cluster_tsne.csv.gz"), colClasses = list(character = "cluster"))
j  <- merge(cm, cr, by = "cell", suffixes = c("_yours", "_ref"))
add("cells found in both runs", nrow(j), nrow(cr), if (nrow(j) == nrow(cr) && nrow(cm) == nrow(cr)) "same" else "DIFFERENT")

sz <- merge(cm[, .(yours = .N), by = cluster], cr[, .(reference = .N), by = cluster], by = "cluster", all = TRUE)
sz[is.na(yours), yours := 0L][is.na(reference), reference := 0L]
sz <- sz[order(as.integer(cluster))]
for (i in seq_len(nrow(sz)))
  add(paste0("cells in cluster ", sz$cluster[i]), sz$yours[i], sz$reference[i],
      if (sz$yours[i] == sz$reference[i]) "same" else "DIFFERENT")

# Adjusted Rand index from the contingency table (Hubert & Arabie 1985). It ignores the
# cluster numbers themselves, so it still works if the same clusters got different ids.
ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  s_ij <- sum(choose(tab, 2)); s_a <- sum(choose(rowSums(tab), 2)); s_b <- sum(choose(colSums(tab), 2))
  expected <- s_a * s_b / choose(n, 2)
  (s_ij - expected) / ((s_a + s_b) / 2 - expected)
}
a <- round(ari(j$cluster_yours, j$cluster_ref), 4)
add("adjusted Rand index (cell clusters)", a, 1, if (a >= 0.999) "same" else if (a >= 0.9) "very close" else "DIFFERENT")
pct <- round(100 * mean(j$cluster_yours == j$cluster_ref), 2)
add("% cells with the same cluster id", pct, 100, if (pct == 100) "same" else if (pct >= 95) "very close" else "DIFFERENT")

# ---- 5. tSNE coordinates --------------------------------------------------------------------
for (ax in c("tSNE_1", "tSNE_2")) {
  r <- round(cor(j[[paste0(ax, "_yours")]], j[[paste0(ax, "_ref")]]), 4)
  add(paste("tSNE correlation,", ax), r, 1, if (r >= 0.9999) "same" else if (r >= 0.95) "very close" else "DIFFERENT (map layout)")
}

res <- rbindlist(rows)
j[, cluster_ref := factor(cluster_ref, levels = as.character(sort(unique(as.integer(cluster_ref)))))]   # 0, 1, 2 ... not 0, 1, 10
fwrite(res, file.path(mine, "comparison_to_reference.csv"))

# ---- Side-by-side tSNE, both colored by the reference clusters -------------------------------
pl <- function(x, y, ttl) ggplot(j, aes(.data[[x]], .data[[y]], color = cluster_ref)) +
  rasterise(geom_point(size = 0.05), dpi = 200) + guides(color = guide_legend(override.aes = list(size = 3), ncol = 1)) +
  labs(title = ttl, x = "tSNE_1", y = "tSNE_2", color = "Reference\ncluster") +
  theme_classic(base_size = 9) + theme(axis.text = element_blank(), axis.ticks = element_blank())
p <- (pl("tSNE_1_yours", "tSNE_2_yours", "Your run") | pl("tSNE_1_ref", "tSNE_2_ref", "Reference run")) +
  plot_layout(guides = "collect")
save_fig(p, out, "tSNE_yours_vs_reference", w = 12, h = 5.5)

n_diff <- sum(grepl("DIFFERENT", res$result))
cat("\nComparison with the reference run:\n\n")
print(res, nrows = 200)
cat(sprintf("\n%d of %d checks match exactly or very closely. Details: %s\n",
            nrow(res) - n_diff, nrow(res), file.path(mine, "comparison_to_reference.csv")))
if (n_diff) cat("Rows marked DIFFERENT are worth reporting in the peer evaluation (see README, 'If your numbers differ').\n")
