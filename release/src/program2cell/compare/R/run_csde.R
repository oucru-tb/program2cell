# Cell-type-specific differential expression with TOAST or TCA, on files written by
# program2cell.compare.methods.toast / .tca.
# Usage: Rscript run_csde.R WORKDIR toast|tca
# In WORKDIR: bulk_cpm.csv (genes x samples), fractions.csv (samples x cell types), design.csv (sample, T).
# Writes:     logfc.csv (genes x cell types): natural-log fold change, treated vs control, per cell type.
args <- commandArgs(trailingOnly = TRUE)
wd <- args[1]; method <- args[2]

cpm <- as.matrix(read.csv(file.path(wd, "bulk_cpm.csv"), row.names = 1, check.names = FALSE))
W <- as.matrix(read.csv(file.path(wd, "fractions.csv"), row.names = 1, check.names = FALSE))
design <- read.csv(file.path(wd, "design.csv"), row.names = 1, check.names = FALSE)
W <- W[colnames(cpm), , drop = FALSE]
Tr <- design[colnames(cpm), "T"]
types <- colnames(W)
if (method %in% c("toast", "tca")) {
  # TOAST / TCA cannot fit a cell type whose fraction is 0 in every sample (NNLS does that on raw real bulk,
  # e.g. COMBAT); floor at 0.001 and renormalise (2026-11-26)
  W <- pmax(W, 1e-3); W <- W / rowSums(W)
}

if (method == "toast") {
  suppressPackageStartupMessages(library(TOAST))
  d <- makeDesign(data.frame(T = factor(Tr, levels = c(0, 1))), W)
  fm <- fitModel(d, cpm)
  res <- csTest(fm, coef = "T", cell_type = NULL, verbose = FALSE)
  out <- sapply(types, function(ct) {
    r <- res[[ct]][rownames(cpm), ]
    log1p(pmax(r$effect_size, -0.99))       # effect_size = beta / mu: relative change in that cell type
  })
} else if (method == "tca") {
  suppressPackageStartupMessages(library(TCA))
  X <- log2(1 + cpm)
  C1 <- matrix(Tr, ncol = 1, dimnames = list(colnames(cpm), "T"))
  mdl <- tca(X = X, W = W, C1 = C1, verbose = FALSE, parallel = FALSE)
  g <- mdl$gammas_hat                        # genes x (cell type . covariate)
  out <- sapply(types, function(ct) g[, paste0(ct, ".T")] * log(2))
} else if (method == "bmind") {
  # bMIND (Wang et al. 2021): sample-level CTS expression on log2(1 + CPM), prior mean = reference profiles,
  # prior covariance = the package default diag(0.5); per-type lfc = treated - control mean of the estimates
  suppressPackageStartupMessages(library(MIND))
  prof <- as.matrix(read.csv(file.path(wd, "profile_cpm.csv"), row.names = 1, check.names = FALSE))
  X <- log2(1 + cpm)
  mu <- log2(1 + prof[rownames(X), types, drop = FALSE])
  K <- length(types)
  cov <- array(0, dim = c(nrow(X), K, K)); for (i in seq_len(nrow(X))) cov[i, , ] <- diag(0.5, K)
  dimnames(cov) <- list(rownames(X), types, types)
  W2 <- W; colnames(W2) <- types
  nc <- as.integer(Sys.getenv("PALM_BMIND_CORES", "4"))
  fit <- bMIND(X, frac = W2, profile = mu, covariance = cov, ncore = nc)
  A <- fit$A                                   # genes x types x samples (log2 scale)
  out <- sapply(types, function(ct) {
    a <- A[rownames(X), ct, colnames(X), drop = TRUE]
    (rowMeans(a[, Tr == 1, drop = FALSE]) - rowMeans(a[, Tr == 0, drop = FALSE])) * log(2)
  })
} else if (method == "enigma") {
  # ENIGMA (Wang et al. 2023), trace-norm model; per-type lfc = treated - control mean of log2(1 + CSE)
  suppressPackageStartupMessages(library(ENIGMA))
  prof <- as.matrix(read.csv(file.path(wd, "profile_cpm.csv"), row.names = 1, check.names = FALSE))
  ref <- prof[rownames(cpm), types, drop = FALSE]
  obj <- create_ENIGMA(bulk = cpm, ref = ref, ref_type = "aggre")
  W2 <- W; colnames(W2) <- types
  obj@result_cell_proportion <- W2
  obj <- ENIGMA_trace_norm(obj, model_tracker = FALSE, Normalize = FALSE, verbose = FALSE)
  cse <- obj@result_CSE                        # SingleCellExperiment: genes x (sample:type)
  M <- as.matrix(SummarizedExperiment::assay(cse))
  ct_lab <- as.character(cse$cell_type); s_lab <- as.character(cse$sample)
  out <- sapply(types, function(ct) {
    a <- log2(1 + pmax(M[rownames(cpm), ct_lab == ct, drop = FALSE], 0))
    colnames(a) <- s_lab[ct_lab == ct]
    a <- a[, colnames(cpm), drop = FALSE]
    (rowMeans(a[, Tr == 1, drop = FALSE]) - rowMeans(a[, Tr == 0, drop = FALSE])) * log(2)
  })
} else {
  stop("method must be toast, tca, bmind or enigma")
}
rownames(out) <- rownames(cpm)
write.csv(out, file.path(wd, "logfc.csv"))
