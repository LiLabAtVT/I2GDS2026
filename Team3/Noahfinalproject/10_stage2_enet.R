#!/usr/bin/env Rscript
# Step 10 (Stage 2, part 2): Elastic Net [alpha = 0.6] on the RF pre-selected gene families.
# R glmnet (the authors worked in R; "Enet[0.6]" = glmnet's alpha mixing parameter, docs/DECISIONS_STAGE2.md E5).
#
#  A. Full-data selection, 4 runs = 2 sample designs x 2 pre-selection lists:
#       chl36 x ours_top3006   (PRIMARY: Stage-1 samples, our RF ranking)
#       chl36 x authors_RF3006 (control: isolates the Enet step, authors' own RF list)
#       all46 x ours_top3006   (authors' apparent design: 46 species, their 'species' row as label)
#       all46 x authors_RF3006
#       sg45  x ours_top3006   (species_group.txt: 45 species, 3 classes fresh/sea/outgroup -> MULTINOMIAL Enet;
#       sg45  x authors_RF3006  "ours" = top-3006 of Stage-1 secondary RF run on this design; E2b)
#     Multinomial: a family is selected if non-zero in ANY class; its score = coef(sea) - coef(fresh).
#     lambda: cv.glmnet (binomial, deviance, nfolds = 10, glmnet defaults) repeated NREP = 100 times with different
#     random folds; CV curves averaged on a common lambda path; lambda.min of the mean curve (E6).
#     Selected families = non-zero coefficients of glmnet(alpha = 0.6) at that lambda; sign > 0 = saltwater (E8).
#  B. Alpha grid 0.1..0.9 (same procedure, 50 repeats) -> compare counts with the authors' RF+Enet[alpha] rows.
#  C. Sensitivity of the PRIMARY run: nfolds 5/10 x type.measure deviance/class x lambda.min/1se.
#  D. Nested CV of the whole 2-stage pipeline (RF ranking + Enet both inside each training fold; outer 5x10 folds
#     from step 09). Inner lambda: 10 averaged cv.glmnet repeats.
#  E. "Authors-style" (optimistic) CV: Enet on a FIXED final feature list (ours, and the authors' 138), same folds.
# Outputs: results/10_enet/*
suppressMessages({library(glmnet); library(parallel)})
args <- commandArgs(TRUE); NC <- if (length(args)) as.integer(args[1]) else 4
P <- "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
IN <- file.path(P, "results/09_stage2_inputs"); OUT <- file.path(P, "results/10_enet")
NREP <- 100; NREP_GRID <- 50; NREP_INNER <- 10; ALPHA <- 0.6
QUICK <- nzchar(Sys.getenv("QUICK"))           # QUICK=1 -> tiny smoke test, writes to OUT/quick
if (QUICK) { NREP <- 4; NREP_GRID <- 2; NREP_INNER <- 2; OUT <- file.path(OUT, "quick"); dir.create(OUT, FALSE) }
t0 <- Sys.time(); logm <- function(...) cat(sprintf("[%7.1fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

B <- as.matrix(read.delim(gzfile(file.path(P, "data/processed/presence_absence_46species.tsv.gz")),
                          row.names = 1, check.names = FALSE))
lab <- lapply(c(chl36 = "chl36", all46 = "all46"), function(d) {
  l <- read.delim(file.path(IN, sprintf("labels_%s.tsv", d))); setNames(l$y_salt, l$species) })
rd <- function(f) readLines(file.path(IN, f))
md <- read.delim(file.path(P, "data/processed/species_metadata.tsv"))
md <- md[md$species_group_label %in% c("fresh_water", "sea_water", "outgroup"), ]
lab$sg45 <- setNames(factor(md$species_group_label), md$matrix_column)
sec <- read.delim(file.path(P, "results/05_rf/secondary_45sp_3class_importance.tsv"))
sec <- sec[order(-sec$importance_MDI), ]
pre <- list(ours_top3006 = list(chl36 = rd("preselect_chl36_ours_top3006.txt"), all46 = rd("preselect_all46_ours_top3006.txt"),
                                sg45 = head(sec$Orthogroup, 3006)),
            authors_RF3006 = rd("preselect_authors_RF3006.txt"))
a138 <- rd("authors_RF_Enet0.6_138.txt")
runs <- data.frame(design = rep(c("chl36", "all46", "sg45"), each = 2), input = rep(c("ours_top3006", "authors_RF3006"), 3))
fam <- function(y) if (is.factor(y) && nlevels(y) > 2) "multinomial" else "binomial"
getX <- function(d, input) { f <- if (input == "authors_RF3006") pre$authors_RF3006 else pre$ours_top3006[[d]]
  B[names(lab[[d]]), f, drop = FALSE] }

# ---- repeated cv.glmnet on a common lambda path; returns averaged-curve lambda choice + single-run stats ----
rep_cv <- function(X, y, alpha, nrep, seed0, nfolds = 10, measure = "deviance", cores = NC) {
  path <- glmnet(X, y, family = fam(y), alpha = alpha)
  lam <- path$lambda
  one <- function(r) {
    set.seed(seed0 + r)
    cv <- cv.glmnet(X, y, family = fam(y), alpha = alpha, lambda = lam, nfolds = nfolds, type.measure = measure)
    m <- s <- rep(NA_real_, length(lam)); i <- match(cv$lambda, lam); m[i] <- cv$cvm; s[i] <- cv$cvsd
    list(cvm = m, cvsd = s, lmin = cv$lambda.min, l1se = cv$lambda.1se)
  }
  rs <- if (cores > 1) mclapply(seq_len(nrep), one, mc.cores = cores) else lapply(seq_len(nrep), one)
  M <- sapply(rs, `[[`, "cvm"); S <- sapply(rs, `[[`, "cvsd")
  mcvm <- rowMeans(M, na.rm = TRUE); mse <- rowMeans(S, na.rm = TRUE)
  imin <- which.min(mcvm); lmin <- lam[imin]
  l1se <- max(lam[mcvm <= mcvm[imin] + mse[imin]], na.rm = TRUE)
  nz <- function(l) length(nzset(path, l))
  single <- data.frame(repeat_id = seq_len(nrep), lambda_min = sapply(rs, `[[`, "lmin"), lambda_1se = sapply(rs, `[[`, "l1se"))
  single$n_min <- sapply(single$lambda_min, nz); single$n_1se <- sapply(single$lambda_1se, nz)
  list(path = path, lam = lam, mcvm = mcvm, lmin = lmin, l1se = l1se, single = single,
       lmin_at_path_end = imin == length(lam))
}
nzset <- function(fit, l) { cf <- coef(fit, s = l)
  if (is.list(cf)) { M <- sapply(cf, function(m) as.matrix(m)[-1, 1]); keep <- rowSums(M != 0) > 0
    return(M[keep, "sea_water", drop = TRUE] - M[keep, "fresh_water", drop = TRUE]) }
  b <- as.matrix(cf)[-1, 1]; b[b != 0] }

# ================= A. full-data selection =================
summ <- list(); allsel <- list()
for (k in seq_len(nrow(runs))) {
  d <- runs$design[k]; inp <- runs$input[k]; tag <- paste(d, inp, sep = "__")
  X <- getX(d, inp); y <- lab[[d]]
  r <- rep_cv(X, y, ALPHA, NREP, seed0 = 1000 * k)
  b <- nzset(r$path, r$lmin)
  freq <- table(unlist(lapply(r$single$lambda_min, function(l) names(nzset(r$path, l))))) / NREP
  out <- data.frame(Orthogroup = names(b), coef = unname(b), direction = ifelse(b > 0, "saltwater", ifelse(b < 0, "freshwater", "outgroup_only")),
                    single_run_selection_freq = as.numeric(freq[names(b)]),
                    rank_in_preselection = match(names(b), colnames(X)), in_authors_138 = names(b) %in% a138)
  out <- out[order(-abs(out$coef)), ]
  write.table(out, file.path(OUT, sprintf("enet_selected_%s.tsv", tag)), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r$single, file.path(OUT, sprintf("enet_lambda_runs_%s.tsv", tag)), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(lambda = r$lam, mean_cv_deviance = r$mcvm,
                         n_nonzero = sapply(r$lam, function(l) length(nzset(r$path, l)))),
              file.path(OUT, sprintf("enet_cvcurve_%s.tsv", tag)), sep = "\t", quote = FALSE, row.names = FALSE)
  allsel[[tag]] <- out
  b1 <- nzset(r$path, r$l1se)
  summ[[tag]] <- data.frame(run = tag, design = d, input = inp, n_samples = nrow(X), n_input = ncol(X),
    authors138_in_input = sum(a138 %in% colnames(X)),
    lambda_min_avg = r$lmin, n_selected_lambda_min = length(b), overlap_138_lambda_min = sum(names(b) %in% a138),
    n_salt_dir = sum(b > 0), n_fresh_dir = sum(b < 0), lambda_min_at_path_end = r$lmin_at_path_end,
    lambda_1se_avg = r$l1se, n_selected_lambda_1se = length(b1), overlap_138_lambda_1se = sum(names(b1) %in% a138),
    single_run_n_min_median = median(r$single$n_min), single_run_n_min_q10 = unname(quantile(r$single$n_min, .1)),
    single_run_n_min_q90 = unname(quantile(r$single$n_min, .9)),
    single_run_n_min_range = paste(range(r$single$n_min), collapse = "-"),
    n_stable_freq_ge_0.5 = sum(freq >= 0.5))
  logm("A ", tag, ": selected=", length(b), " (overlap 138=", sum(names(b) %in% a138), "), 1se=", length(b1),
       ", single-run median=", median(r$single$n_min))
}
S <- do.call(rbind, summ)
write.table(S, file.path(OUT, "enet_fulldata_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ================= B. alpha grid =================
auth_n <- c(`0.1` = 181, `0.2` = 160, `0.3` = 141, `0.4` = 117, `0.5` = 108, `0.6` = 138, `0.7` = 78, `0.8` = 67, `0.9` = 46)
G <- list()
for (k in seq_len(nrow(runs))) for (a in seq(0.1, 0.9, 0.1)) {
  d <- runs$design[k]; inp <- runs$input[k]; X <- getX(d, inp); y <- lab[[d]]
  r <- rep_cv(X, y, a, NREP_GRID, seed0 = 50000 + 1000 * k + round(a * 100))
  b <- nzset(r$path, r$lmin)
  G[[length(G) + 1]] <- data.frame(design = d, input = inp, alpha = a, n_selected_avgcurve = length(b),
    overlap_authors138 = sum(names(b) %in% a138), single_run_n_median = median(r$single$n_min),
    single_run_n_q10 = unname(quantile(r$single$n_min, .1)), single_run_n_q90 = unname(quantile(r$single$n_min, .9)),
    authors_n = unname(auth_n[sprintf("%.1f", a)]))
}
G <- do.call(rbind, G); write.table(G, file.path(OUT, "alpha_grid.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
logm("B alpha grid done")

# ================= C. sensitivity of PRIMARY =================
X <- getX("chl36", "ours_top3006"); y <- lab$chl36; C <- list()
for (nf in c(5, 10)) for (ms in c("deviance", "class")) {
  r <- rep_cv(X, y, ALPHA, NREP, seed0 = 90000 + nf * 10 + (ms == "class"), nfolds = nf, measure = ms)
  for (rule in c("lambda.min", "lambda.1se")) {
    b <- nzset(r$path, if (rule == "lambda.min") r$lmin else r$l1se)
    C[[length(C) + 1]] <- data.frame(nfolds = nf, type.measure = ms, rule = rule, n_selected = length(b),
      overlap_authors138 = sum(names(b) %in% a138), overlap_primary = sum(names(b) %in% allsel[["chl36__ours_top3006"]]$Orthogroup))
  }
}
C <- do.call(rbind, C); write.table(C, file.path(OUT, "sensitivity_primary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
logm("C sensitivity done")

# ================= metrics =================
auc <- function(y, p) { n1 <- sum(y == 1); n0 <- sum(y == 0); if (!n1 || !n0) return(NA)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
mets <- function(y, p) { yh <- as.integer(p >= 0.5)
  c(acc = mean(yh == y), bal_acc = mean(c(mean(yh[y == 1] == 1), mean(yh[y == 0] == 0)), na.rm = TRUE), auc = auc(y, p)) }
fit_predict <- function(Xtr, ytr, Xte, seed0) {   # inner lambda by averaged repeated CV (sequential inside a worker)
  r <- rep_cv(Xtr, ytr, ALPHA, NREP_INNER, seed0 = seed0, cores = 1)
  list(p = as.numeric(predict(r$path, Xte, s = r$lmin, type = "response")), sel = names(nzset(r$path, r$lmin)))
}

# ================= D. nested CV of the 2-stage pipeline =================
ND <- list(); NP <- list()
for (d in c("chl36", "all46")) {
  folds <- read.delim(file.path(IN, sprintf("outer_folds_%s.tsv", d)))
  ftop <- read.delim(gzfile(file.path(IN, sprintf("fold_top3006_%s.tsv.gz", d))))
  fids <- sort(unique(folds$fold_id)); if (QUICK) fids <- fids[1:3]
  final <- allsel[[paste0(d, "__ours_top3006")]]$Orthogroup
  res <- mclapply(fids, function(f) {
    tr <- folds$species[folds$fold_id == f & folds$role == "train"]; te <- folds$species[folds$fold_id == f & folds$role == "test"]
    feats <- ftop$Orthogroup[ftop$fold_id == f][order(ftop$rank[ftop$fold_id == f])]
    fp <- fit_predict(B[tr, feats], lab[[d]][tr], B[te, feats, drop = FALSE], seed0 = 200000 + 1000 * f)
    m <- mets(lab[[d]][te], fp$p)
    list(fold = data.frame(design = d, fold_id = f, t(m), n_selected = length(fp$sel),
                           overlap_authors138 = sum(fp$sel %in% a138), overlap_fulldata_selection = sum(fp$sel %in% final)),
         pred = data.frame(design = d, fold_id = f, species = te, y_salt = lab[[d]][te], p_salt = fp$p))
  }, mc.cores = NC)
  ND[[d]] <- do.call(rbind, lapply(res, `[[`, "fold")); NP[[d]] <- do.call(rbind, lapply(res, `[[`, "pred"))
  logm("D nested ", d, ": acc=", round(mean(ND[[d]]$acc), 3), " bal_acc=", round(mean(ND[[d]]$bal_acc), 3),
       " auc=", round(mean(ND[[d]]$auc, na.rm = TRUE), 3), " median n_sel=", median(ND[[d]]$n_selected))
}
ND <- do.call(rbind, ND); NP <- do.call(rbind, NP)
write.table(ND, file.path(OUT, "nested_cv_folds.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sp <- aggregate(cbind(p_salt, wrong = as.integer((p_salt >= .5) != y_salt)) ~ design + species + y_salt, NP, mean)
names(sp)[names(sp) == "wrong"] <- "frac_folds_misclassified"
write.table(sp[order(sp$design, -sp$frac_folds_misclassified), ], file.path(OUT, "nested_cv_species_predictions.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ================= E. authors-style (optimistic) CV on fixed lists =================
E <- list()
for (d in c("chl36", "all46")) {
  folds <- read.delim(file.path(IN, sprintf("outer_folds_%s.tsv", d))); fids <- sort(unique(folds$fold_id)); if (QUICK) fids <- fids[1:3]
  for (lst in c("ours_final", "authors_138")) {
    feats <- if (lst == "authors_138") a138 else allsel[[paste0(d, "__ours_top3006")]]$Orthogroup
    m <- do.call(rbind, mclapply(fids, function(f) {
      tr <- folds$species[folds$fold_id == f & folds$role == "train"]; te <- folds$species[folds$fold_id == f & folds$role == "test"]
      fp <- fit_predict(B[tr, feats], lab[[d]][tr], B[te, feats, drop = FALSE], seed0 = 400000 + 1000 * f)
      mets(lab[[d]][te], fp$p) }, mc.cores = NC))
    E[[length(E) + 1]] <- data.frame(design = d, feature_list = lst, n_features = length(feats),
      acc = mean(m[, "acc"]), bal_acc = mean(m[, "bal_acc"]), auc = mean(m[, "auc"], na.rm = TRUE))
  }
}
# sg45 (3-class): stratified 5x10 folds made here; metric = multiclass accuracy only
strat <- function(y, seed) { set.seed(seed); f <- integer(length(y))
  for (lv in levels(y)) { i <- which(y == lv); f[i] <- sample(rep_len(1:5, length(i))) }; f }
for (lst in c("ours_final", "authors_138")) {
  y <- lab$sg45; feats <- if (lst == "authors_138") a138 else allsel[["sg45__ours_top3006"]]$Orthogroup
  jobs <- expand.grid(rep = 1:(if (QUICK) 1 else 10), fold = 1:5)
  accs <- unlist(mclapply(seq_len(nrow(jobs)), function(j) {
    f <- strat(y, 7000 + jobs$rep[j]); te <- f == jobs$fold[j]
    r <- rep_cv(B[names(y)[!te], feats], y[!te], ALPHA, NREP_INNER, seed0 = 500000 + 100 * j, cores = 1)
    pr <- predict(r$path, B[names(y)[te], feats, drop = FALSE], s = r$lmin, type = "class")
    mean(pr == as.character(y[te])) }, mc.cores = NC))
  E[[length(E) + 1]] <- data.frame(design = "sg45", feature_list = lst, n_features = length(feats),
                                   acc = mean(accs), bal_acc = NA, auc = NA)
}
E <- do.call(rbind, E); write.table(E, file.path(OUT, "optimistic_cv_fixed_lists.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
logm("E optimistic CV done")

nsum <- aggregate(cbind(acc, bal_acc, auc, n_selected, overlap_authors138) ~ design, ND, mean)
write.table(nsum, file.path(OUT, "nested_cv_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(sprintf("glmnet %s, R %s, NREP=%d, NREP_GRID=%d, NREP_INNER=%d, alpha=%.1f, runtime %.0fs",
                     packageVersion("glmnet"), getRversion(), NREP, NREP_GRID, NREP_INNER, ALPHA,
                     as.numeric(Sys.time() - t0, units = "secs")), "",
             "== A. full-data selection ==", capture.output(print(S, row.names = FALSE)), "",
             "== B. alpha grid ==", capture.output(print(G, row.names = FALSE)), "",
             "== C. sensitivity (primary) ==", capture.output(print(C, row.names = FALSE)), "",
             "== D. nested CV (2-stage pipeline) ==", capture.output(print(nsum, row.names = FALSE)), "",
             "== E. optimistic CV on fixed lists ==", capture.output(print(E, row.names = FALSE))),
           file.path(OUT, "step10_summary.txt"))
logm("DONE")
