# BayesPrism (Chu et al. 2022, Nature Cancer; Gibbs sampling) on files written by
# program2cell.compare.methods.bayesprism. Same inputs as run_instaprism.R, so the two differ only in the solver.
# Usage: Rscript run_bayesprism.R WORKDIR N_CORES
# In WORKDIR: sc_counts.mtx (genes x cells), sc_genes.txt, sc_labels.txt (one label per cell),
#             bulk_counts.csv (genes x samples, first column gene).
# Writes:     theta.csv (samples x cell types, final Gibbs theta), Z_<celltype>.csv (samples x genes,
#             posterior mean expression of that type), genes_used.txt.
suppressPackageStartupMessages({
  library(Matrix)
  library(BayesPrism)
})
args <- commandArgs(trailingOnly = TRUE)
wd <- args[1]; n_cores <- as.integer(args[2])

sc <- readMM(file.path(wd, "sc_counts.mtx"))
genes <- readLines(file.path(wd, "sc_genes.txt"))
labels <- readLines(file.path(wd, "sc_labels.txt"))
sc <- t(as.matrix(sc))                       # cells x genes (new.prism wants cells in rows)
colnames(sc) <- genes
rownames(sc) <- paste0("cell", seq_len(nrow(sc)))
bulk <- t(as.matrix(read.csv(file.path(wd, "bulk_counts.csv"), row.names = 1, check.names = FALSE)))

common <- intersect(colnames(sc), colnames(bulk))
sc <- sc[, common, drop = FALSE]; bulk <- bulk[, common, drop = FALSE]

# defaults of the BayesPrism tutorial; cell states = cell types (as for InstaPrism); no malignant key
bp <- new.prism(reference = sc, mixture = bulk, input.type = "count.matrix",
                cell.type.labels = labels, cell.state.labels = labels, key = NULL,
                outlier.cut = 0.01, outlier.fraction = 0.1)
res <- run.prism(prism = bp, n.cores = n_cores)

theta <- get.fraction(bp = res, which.theta = "final", state.or.type = "type")   # samples x types
write.csv(theta, file.path(wd, "theta.csv"))
used <- NULL
for (ct in colnames(theta)) {
  Z <- get.exp(bp = res, state.or.type = "type", cell.name = ct)                  # samples x genes
  used <- colnames(Z)
  write.csv(Z, file.path(wd, paste0("Z_", ct, ".csv")))
}
writeLines(used, file.path(wd, "genes_used.txt"))
