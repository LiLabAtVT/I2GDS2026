# Step 4. Reproducibility check: compare this run with the original pipeline outputs in expected/.
# Prints PASS/FAIL for each table; exits with status 1 if anything differs.
source("scripts/00_config.R")
ok <- TRUE
check <- function(name, a, b) {
  same <- isTRUE(all.equal(a, b, check.attributes = FALSE))
  cat(sprintf("%-45s %s\n", name, if (same) "PASS" else "FAIL"))
  if (!same) {
    if (is.data.frame(a)) print(head(cbind(a, expected = b[[ncol(b)]]), 10))
    else { cat("  new:     ", a, sep = "\n    "); cat("  expected:", b, sep = "\n    ") }
  }
  ok <<- ok && same
}
key <- function(d, cols) d[do.call(order, d[cols]), , drop = FALSE]

new <- fread(file.path(OUT, "01_replicates_per_group.tsv"), data.table = FALSE)
exp <- fread("expected/replicates_per_group.tsv", data.table = FALSE)
check("samples kept per group (step 1)", key(new, 1:3)[, c(1:3, 5)], key(exp, 1:3)[, c(1:3, 5)])

new <- fread(file.path(OUT, "02_n_DEGs_per_time.tsv"), data.table = FALSE)
exp <- fread("expected/n_responsive_genes_per_time.tsv", data.table = FALSE)
check("DEGs per genotype x time (step 2)", key(new, 1:3)[, 1:4], key(exp, 1:3)[, 1:4])

new <- fread(file.path(OUT, "03_CH_vs_Am_onset_timing.tsv"), data.table = FALSE)
exp <- fread("expected/CH_vs_Am_onset_timing.tsv", data.table = FALSE)
check("CH vs Am onset timing (step 3)", key(new, 1:2), key(exp, 1:2))

new <- readLines(file.path(OUT, "03_CH_vs_Am_summary.txt"))[1:3]
exp <- readLines("expected/CH_vs_Am_summary.txt")[1:3]
check("CH vs Am summary lines (step 3)", new, exp)

if (TEST) cat("\nTEST mode uses 2000 genes, so FAIL is expected for steps 2-3.\n")
if (!ok && !TEST) quit(status = 1)
