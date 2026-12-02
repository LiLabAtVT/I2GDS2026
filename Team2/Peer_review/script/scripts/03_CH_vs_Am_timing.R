# Step 3. Does Chinese chestnut respond earlier or more strongly than American chestnut?
# For every gene and genotype, using the 4 primary time points (6h, 24h, 4d, 11d):
#   onset = first time point where the gene is responsive (step 2 'sig') in its peak direction
#   peak  = shrunken log2FC with the largest absolute value
# Genes responsive in both CH and Am in the same direction are then compared:
#   timing   : which genotype reaches onset first  -> binomial test (H0: 50/50)
#   magnitude: |peak| of CH vs |peak| of Am        -> paired Wilcoxon test
# Input : results/02_response_all_genes.tsv
# Output: results/03_gene_timing_metrics.tsv   one row per gene, onset/peak per genotype
#         results/03_CH_vs_Am_onset_timing.tsv  counts of CH earlier / Am earlier / same time
#         results/03_CH_vs_Am_summary.txt       the key numbers and p-values
#         results/03_CH_vs_Am_timing_and_magnitude.pdf  (page 1 timing, page 2 magnitude)
source("scripts/00_config.R")

resp <- fread(file.path(OUT, "02_response_all_genes.tsv"), data.table = FALSE) %>%
  filter(time %in% TIMES_PRIMARY) %>%
  mutate(time = factor(time, levels = TIMES_PRIMARY)) %>% arrange(gene, genotype, time)

metrics <- resp %>% group_by(gene, genotype) %>% summarise(
  peak_lfc  = lfc_shrunk[which.max(abs(lfc_shrunk))],
  onset_idx = { k <- which(sig & sign(lfc_shrunk) == sign(peak_lfc)); if (length(k)) min(k) else NA_integer_ },
  .groups = "drop") %>%
  mutate(responsive = !is.na(onset_idx),
         direction  = ifelse(responsive, ifelse(peak_lfc > 0, "up", "down"), NA),
         onset_time = TIMES_PRIMARY[onset_idx])

wide <- metrics %>%
  pivot_wider(id_cols = gene, names_from = genotype,
              values_from = c(responsive, direction, onset_idx, onset_time, peak_lfc),
              names_glue = "{genotype}_{.value}") %>%
  mutate(both_same_direction = CH_responsive & Am_responsive & CH_direction == Am_direction,
         CH_earlier_by = ifelse(both_same_direction, Am_onset_idx - CH_onset_idx, NA))
write_tsv(wide, file.path(OUT, "03_gene_timing_metrics.tsv"))

both <- wide %>% filter(both_same_direction) %>%
  mutate(timing = case_when(CH_earlier_by > 0 ~ "CH earlier",
                            CH_earlier_by < 0 ~ "Am earlier", TRUE ~ "same time"))
timing <- both %>% count(CH_direction, timing)
write_tsv(timing, file.path(OUT, "03_CH_vs_Am_onset_timing.tsv"))

lines <- c()
for (d in c("up", "down")) {
  b <- both %>% filter(CH_direction == d)
  n_ch <- sum(b$CH_earlier_by > 0); n_am <- sum(b$CH_earlier_by < 0)
  bt <- binom.test(n_ch, n_ch + n_am)
  w  <- wilcox.test(abs(b$CH_peak_lfc), abs(b$Am_peak_lfc), paired = TRUE)
  lines <- c(lines, sprintf(
    "%s-regulated in both (n=%d): CH earlier %d, Am earlier %d, same %d (binomial p=%.2g); median |peak| CH %.2f vs Am %.2f (paired Wilcoxon p=%.2g)",
    d, nrow(b), n_ch, n_am, nrow(b) - n_ch - n_am, bt$p.value,
    median(abs(b$CH_peak_lfc)), median(abs(b$Am_peak_lfc)), w$p.value))
}
lines <- c(lines, sprintf("Responsive genes (6h-11d): CH %d, Am %d, F1 %d",
                          sum(wide$CH_responsive), sum(wide$Am_responsive), sum(wide$F1_responsive)))
writeLines(lines, file.path(OUT, "03_CH_vs_Am_summary.txt"))
cat(lines, sep = "\n")

p1 <- ggplot(timing, aes(timing, n, fill = timing)) + geom_col() +
  facet_wrap(~CH_direction, labeller = label_both) +
  scale_fill_manual(values = c("CH earlier" = GENO_COLS[["CH"]], "Am earlier" = GENO_COLS[["Am"]],
                               "same time" = "grey60"), guide = "none") +
  labs(x = NULL, y = "Genes responsive in both CH and Am",
       title = "Which genotype reaches significance first?")
p2 <- ggplot(both, aes(abs(Am_peak_lfc), abs(CH_peak_lfc))) +
  geom_point(alpha = 0.25, size = 0.7) + geom_abline(linetype = 2) +
  facet_wrap(~CH_direction, labeller = label_both) + coord_equal() +
  labs(x = "|peak log2FC| Am", y = "|peak log2FC| CH", title = "Peak response magnitude")
pdf(file.path(OUT, "03_CH_vs_Am_timing_and_magnitude.pdf"), width = 8, height = 5)
print(p1); print(p2)
dev.off()
cat("Step 3 done\n")
