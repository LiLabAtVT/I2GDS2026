# Step 1. Sample QC: which samples are good enough to use?
# Input : input/chestnut_gene_counts.txt (+ .summary), input/host_star_manifest.tsv
# Output: results/01_sample_table.tsv        one row per sample, with use = TRUE/FALSE and why
#         results/01_replicates_per_group.tsv trees kept per genotype x time x treatment
#         results/01_within_group_correlation.tsv  basis for the QP020 outlier call
#         results/01_host_reads_per_sample.pdf, results/01_PCA_6h_11d.pdf
source("scripts/00_config.R")

# ---- read inputs -------------------------------------------------------------
m <- fread(META, data.table = FALSE)
meta <- data.frame(
  sample    = m$sample_id,
  genotype  = factor(m$ancestry, levels = GENOTYPES),
  time      = factor(m$timepoint, levels = TIMES_ALL),
  treatment = factor(ifelse(m$treatment == 1, "Inoculated", "Control"),
                     levels = c("Control", "Inoculated")),
  tree = m$tree, year = m$year)

x <- fread(COUNTS, skip = "Geneid", data.table = FALSE)
counts <- as.matrix(x[, -(1:6)])                       # first 6 columns = gene info
rownames(counts) <- x$Geneid
colnames(counts) <- sub("\\.Aligned.*$", "", basename(colnames(counts)))
stopifnot(setequal(meta$sample, colnames(counts)))     # every sample has counts and metadata
counts <- counts[, meta$sample]

# ---- flag samples ------------------------------------------------------------
# Infected bark can be mostly fungal RNA, leaving too few host reads for reliable counts.
meta$assigned <- colSums(counts)
meta$use      <- meta$assigned >= MIN_ASSIGNED & !meta$sample %in% OUTLIERS
meta$reason   <- ifelse(meta$assigned < MIN_ASSIGNED, "fewer than 2 M host reads",
                 ifelse(meta$sample %in% OUTLIERS, "outlier (low within-group correlation)", ""))
meta$group    <- group_name(meta$genotype, meta$time, meta$treatment)
write_tsv(meta, file.path(OUT, "01_sample_table.tsv"))
cat("Samples:", nrow(meta), " used:", sum(meta$use), " excluded:", sum(!meta$use), "\n")
print(meta[!meta$use, c("sample", "genotype", "time", "treatment", "assigned", "reason")])

reps <- meta %>% group_by(genotype, time, treatment) %>%
  summarise(n_sequenced = n(), n_kept = sum(use),
            excluded = paste(sample[!use], collapse = ","), .groups = "drop")
write_tsv(reps, file.path(OUT, "01_replicates_per_group.tsv"))

p <- ggplot(meta, aes(time, assigned / 1e6, colour = treatment)) +
  geom_hline(yintercept = MIN_ASSIGNED / 1e6, linetype = 2) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +
  facet_wrap(~genotype) + scale_y_log10() +
  scale_colour_manual(values = c(Control = "grey55", Inoculated = "#CC2936")) +
  labs(x = NULL, y = "Assigned host read pairs (millions, log scale)",
       title = "Host reads per sample (dashed line = 2 M cut-off)")
ggsave(file.path(OUT, "01_host_reads_per_sample.pdf"), p, width = 9, height = 4)

# ---- outlier check and PCA ----------------------------------------------------
kept <- meta[meta$assigned >= MIN_ASSIGNED, ]
dds  <- DESeqDataSetFromMatrix(counts[, kept$sample], kept, design = ~ group)
dds  <- estimateSizeFactors(dds)
dds  <- dds[rowSums(counts(dds, normalized = TRUE) >= 10) >= 3, ]
vsd  <- vst(dds, blind = TRUE)
top  <- order(matrixStats::rowVars(assay(vsd)), decreasing = TRUE)[1:2000]

# Each sample's mean correlation with the other replicates of its group.
cors <- cor(assay(vsd)[top, ])
within <- sapply(kept$sample, function(s) {
  mates <- setdiff(kept$sample[kept$group == kept$group[kept$sample == s]], s)
  if (length(mates) == 0) NA else mean(cors[s, mates])
})
wc <- data.frame(sample = kept$sample, group = kept$group, mean_cor_with_group = round(within, 3))
write_tsv(wc[order(wc$mean_cor_with_group), ], file.path(OUT, "01_within_group_correlation.tsv"))

prim <- vsd[, vsd$sample %in% meta$sample[meta$use] & vsd$time %in% TIMES_PRIMARY]
pc   <- prcomp(t(assay(prim)[order(matrixStats::rowVars(assay(prim)), decreasing = TRUE)[1:2000], ]))
ve   <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
d    <- cbind(as.data.frame(colData(prim)), pc$x[, 1:2])
p <- ggplot(d, aes(PC1, PC2, colour = genotype, shape = treatment)) +
  geom_point(size = 2.6) +
  ggrepel::geom_text_repel(aes(label = time), size = 2.6, show.legend = FALSE) +
  scale_colour_manual(values = GENO_COLS) + scale_shape_manual(values = c(1, 17)) +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
       title = "PCA of used samples, 6h-11d (top 2000 variable genes)")
ggsave(file.path(OUT, "01_PCA_6h_11d.pdf"), p, width = 8, height = 6)
cat("PC1 explains", ve[1], "% of variance\nStep 1 done\n")
