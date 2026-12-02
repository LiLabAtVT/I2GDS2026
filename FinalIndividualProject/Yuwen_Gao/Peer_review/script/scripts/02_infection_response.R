# Step 2. Differential expression: infection response of each genotype at each time point.
# Model : one DESeq2 model, design ~ 0 + group (group = genotype_time_treatment, 30 groups),
#         so all comparisons share the same dispersion estimates.
# Test  : Inoculated vs Control within each genotype x time (15 contrasts),
#         log2FC shrunk with ashr; "responsive" = padj < 0.05 and |shrunken log2FC| >= 1.
# Input : results/01_sample_table.tsv (from step 1), input/chestnut_gene_counts.txt
# Output: results/02_response_all_genes.tsv   every gene x genotype x time (log2FC, padj, sig)
#         results/02_n_DEGs_per_time.tsv       number of up / down DEGs per genotype x time
#         results/02_n_DEGs_per_time.pdf
#         results/02_dds.rds                   fitted DESeq2 object (for re-use)
source("scripts/00_config.R")
suppressPackageStartupMessages(library(BiocParallel))
register(MulticoreParam(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))

meta <- fread(file.path(OUT, "01_sample_table.tsv"), data.table = FALSE)
meta <- meta[meta$use, ]
meta$group <- factor(meta$group)
rownames(meta) <- meta$sample

x <- fread(COUNTS, skip = "Geneid", data.table = FALSE)
counts <- as.matrix(x[, -(1:6)]); rownames(counts) <- x$Geneid
colnames(counts) <- sub("\\.Aligned.*$", "", basename(colnames(counts)))
counts <- counts[, meta$sample]
storage.mode(counts) <- "integer"

dds <- DESeqDataSetFromMatrix(counts, meta, design = ~ 0 + group)
dds <- estimateSizeFactors(dds)
dds <- dds[rowSums(counts(dds, normalized = TRUE) >= 10) >= 3, ]   # expressed genes only
if (TEST) { set.seed(1); dds <- dds[sample(nrow(dds), 2000), ]; cat("TEST mode: 2000 genes\n") }
cat("Genes tested:", nrow(dds), " samples:", ncol(dds), "\n")
dds <- DESeq(dds, parallel = TRUE, quiet = TRUE)
saveRDS(dds, file.path(OUT, "02_dds.rds"))

resp <- list()
for (g in GENOTYPES) for (t in TIMES_ALL) {
  v <- response_contrast(dds, g, t)
  r <- results(dds, contrast = v, alpha = PADJ)
  s <- lfcShrink(dds, contrast = v, res = r, type = "ashr", quiet = TRUE)
  resp[[paste(g, t)]] <- data.frame(gene = rownames(r), genotype = g, time = t,
                                    baseMean = r$baseMean, log2FC = r$log2FoldChange,
                                    lfc_shrunk = s$log2FoldChange, pvalue = r$pvalue, padj = r$padj)
  cat("done", g, t, "\n")
}
resp <- bind_rows(resp)
resp$sig <- !is.na(resp$padj) & resp$padj < PADJ & abs(resp$lfc_shrunk) >= LFC_MIN
write_tsv(resp, file.path(OUT, "02_response_all_genes.tsv"))

nde <- resp %>% filter(sig) %>%
  mutate(direction = ifelse(lfc_shrunk > 0, "Up", "Down")) %>%
  count(genotype, time, direction) %>%
  complete(genotype, time = TIMES_ALL, direction, fill = list(n = 0)) %>%
  mutate(time = factor(time, levels = TIMES_ALL)) %>% arrange(genotype, time, direction)
n_inoc <- meta %>% filter(treatment == "Inoculated") %>% count(genotype, time, name = "n_inoc")
nde <- left_join(nde, n_inoc, by = c("genotype", "time")) %>%
  mutate(time = factor(time, levels = TIMES_ALL))   # join turns time back into text; keep 6h..30d order
write_tsv(nde, file.path(OUT, "02_n_DEGs_per_time.tsv"))
print(as.data.frame(nde))

p <- ggplot(nde, aes(time, ifelse(direction == "Up", n, -n), fill = genotype)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 0) +
  annotate("rect", xmin = 4.5, xmax = 5.5, ymin = -Inf, ymax = Inf, alpha = 0.08) +
  annotate("text", x = 5, y = Inf, label = "exploratory\n(n = 1-2 inoculated)", vjust = 1.3, size = 3) +
  scale_fill_manual(values = GENO_COLS) +
  labs(x = NULL, y = "DEGs (down < 0 < up)",
       title = "Infection-responsive genes (padj < 0.05, |shrunken log2FC| >= 1)")
ggsave(file.path(OUT, "02_n_DEGs_per_time.pdf"), p, width = 8, height = 5)
cat("Step 2 done\n")
