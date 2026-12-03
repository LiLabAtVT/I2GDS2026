# GWAS and PCA for Fusarium Head Blight (FHB) in wheat
# 1. GWAS with rrBLUP
# 2. PCA from the SVD of the genomic relationship matrix
# 3. Single-marker linear regression and Manhattan plot

# Install the required packages 
install.packages(c("rrBLUP", "dplyr", "stringr"))

# Load the required libraries
library(rrBLUP)
library(dplyr)
library(stringr)

######################################################################################################
# 1. Data Processing Steps
######################################################################################################
# Load the genotypic and phenotypic data files
geno  <- read.csv("Geno_I2GDS.csv")
pheno <- read.csv("Pheno_I2GDS.csv")

# Make line names the row names and remove the first column (SNPs are coded 0, 1, 2)
rownames(geno) <- geno$X
geno <- geno[, -1]

# Keep only the lines that have both genotypic and phenotypic information
common_lines <- intersect(rownames(geno), pheno$line)

# Subset geno and pheno based on common_lines
geno  <- geno[rownames(geno) %in% common_lines, ]
pheno <- pheno[pheno$line %in% common_lines, ]

# Make the genotype file as required by rrBLUP: SNPs in rows, lines in columns
geno <- t(geno)
geno <- geno[, match(pheno$line, colnames(geno))]
geno_PCA <- geno      # keep the 0/1/2 coding for PCA and regression
geno <- geno - 1      # recode to -1/0/1 for rrBLUP

# Quality check
if (all(colnames(geno) == pheno$line)) {
  print("Good to proceed to next step")
} else {
  stop("pheno$line should match the colnames of geno")
}

#############################################################################
# Processing the genotype file for rrBLUP
# The first 3 columns must be marker, chromosome and position
#############################################################################

chr <- strsplit(rownames(geno), "_")
ch  <- sapply(chr, function(x) x[1])
ch  <- sub("^S", "", ch)
pos <- as.numeric(sapply(chr, function(x) x[2]))
marker_info <- data.frame(
  marker     = rownames(geno),
  chromosome = ch,
  position   = pos
)

# Combine marker_info and geno to make final_geno
final_geno <- cbind(marker_info, geno)

# Run the GWAS analysis
gwas_result <- GWAS(pheno = pheno,
                    geno = final_geno,
                    fixed = NULL,
                    n.PC = 0,
                    n.core = 2,
                    P3D = TRUE,
                    plot = TRUE)

###################################################################################################################
# 2. PCA to check population structure
###################################################################################################################
# The genomic relationship matrix (VanRaden 2008) is built and decomposed with SVD to make the PCA plot
M   <- t(geno_PCA)                          # lines x SNPs, coded 0/1/2
W   <- scale(M, scale = FALSE)              # center each SNP
p   <- attributes(W)[["scaled:center"]] / 2 # allele frequencies
WWt <- tcrossprod(W)
K   <- WWt / (2 * crossprod(p, 1 - p)[[1]])

# Plot PCA
pca <- svd(K)
UD2 <- pca$u %*% diag(pca$d)
plot(UD2[, 1], UD2[, 2], xlab = "PC1", ylab = "PC2", pch = 16, main = "PCA of genomic relationship matrix")

#########################################################################################################################
# 3. Run the regression model to find marker-trait associations (no clear structure was seen in the population)
#########################################################################################################################
# Simple linear regression using geno_PCA (0/1/2 coding)
geno_PCA <- t(geno_PCA)   # lines x SNPs

# Check the dimensions before moving forward
if (nrow(geno_PCA) == nrow(pheno)) {
  print("Good to go")
} else {
  stop("Dimensions do not match")
}

m <- ncol(geno_PCA)
pval <- numeric(m)
for (i in 1:m) {
  Xi <- geno_PCA[, i]
  if (length(unique(Xi)) == 1) {
    pval[i] <- 1          # monomorphic SNP
  } else {
    fiti <- lm(pheno$fhb ~ Xi)
    pval[i] <- coef(summary(fiti))["Xi", "Pr(>|t|)"]
  }
}

# Convert results to a data frame
results <- data.frame(
  SNP = colnames(geno_PCA),
  FHB_pvalue = pval
)

#########################################################################################################################
# Manhattan plot
#########################################################################################################################
cols      <- c("#7D66C5", "#71A564", "#B666A8", "#AC984D", "#6F96C8", "#BC6942", "#BE5D6D")
chr_order <- paste0(rep(1:7, each = 3), c("A", "B", "D"))

# Parse chromosome/position, build cumulative x and one color per homoeologous group
md <- results %>%
  mutate(Chr = factor(str_extract(SNP, "[1-7][ABD]"), levels = chr_order),
         Pos = as.numeric(str_extract(SNP, "(?<=_)\\d+$"))) %>%
  filter(!is.na(Chr), !is.na(Pos))

off <- md %>%
  group_by(Chr) %>%
  summarise(len = max(Pos), .groups = "drop") %>%
  mutate(start = cumsum(len) - len, mid = start + len / 2)

md <- md %>%
  left_join(off, by = "Chr") %>%
  mutate(x = Pos + start, col = cols[as.integer(substr(Chr, 1, 1))])

manhattan <- function(trait, thr = 4.6, file = NULL) {
  if (!is.null(file)) {
    png(file, width = 14, height = 6, units = "in", res = 300)
    on.exit(dev.off())
  }
  y <- -log10(pmax(md[[trait]], 1e-300))
  par(mar = c(5, 5, 4, 2))
  plot(md$x, y, type = "n", xaxt = "n", xlab = "", ylab = "-log10(p-value)",
       main = trait, cex.main = 1.6, cex.lab = 1.3,
       ylim = c(0, max(y, thr, na.rm = TRUE) * 1.05))
  abline(v = off$start[-1], col = "grey90")
  points(md$x, y, col = md$col, pch = 16, cex = 0.9)
  abline(h = thr, col = "red", lty = 2, lwd = 1.2)
  axis(1, at = off$mid, labels = off$Chr, las = 2, tick = FALSE, cex.axis = 1.1)
}

manhattan("FHB_pvalue")                                # draw on screen
manhattan("FHB_pvalue", file = "FHB_manhattan.png")   # save a 300 dpi PNG
