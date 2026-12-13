# Independent check of the Python REML + Hartung-Knapp implementation (p1_meta.py) against metafor::rma(method="REML", test="knha").
#   Rscript check_meta_vs_metafor.R research-data   -> meta_out/METAFOR_CHECK.csv; prints max absolute differences
suppressMessages({library(data.table); library(metafor)})
R <- commandArgs(TRUE)[1]; O <- file.path(R, "meta_out"); set.seed(20261117)
L <- fread(file.path(R, "genemap", "LONG.tsv.gz")); U <- fread(file.path(O, "USED_CONTRASTS.csv")); A <- fread(file.path(R, "meta", "ANALYSIS_SET.csv"))
res <- list()
for (f in list.files(file.path(O, "pooled"), full.names = TRUE)) {
  key <- gsub("__", "|", sub("\\.tsv\\.gz$", "", basename(f))); P <- fread(f); u <- U[stratum == key]
  d <- merge(L[contrast %in% u$contrast], u[, .(contrast, accession)], by = "contrast")
  g <- sample(P[k >= 3, gene], min(40, sum(P$k >= 3)))
  for (x in g) { y <- d[gene_human == x]; m <- rma(yi = y$log2fc, sei = y$se, method = "REML", test = "knha", control = list(maxiter = 1000, stepadj = .5))
    p <- P[gene == x]; res[[length(res) + 1]] <- data.table(stratum = key, gene = x, k = nrow(y), est_py = p$log2fc, est_mf = m$b[1], se_py = p$se, se_mf = m$se, tau2_py = p$tau2, tau2_mf = m$tau2, p_py = p$p, p_mf = m$pval) }
}
X <- rbindlist(res); fwrite(X, file.path(O, "METAFOR_CHECK.csv"))
cat(sprintf("METAFOR_CHECK genes %d strata %d | max |diff| est %.2e se %.2e tau2 %.2e p %.2e | corr p %.6f\n", nrow(X), uniqueN(X$stratum),
  max(abs(X$est_py - X$est_mf)), max(abs(X$se_py - X$se_mf)), max(abs(X$tau2_py - X$tau2_mf)), max(abs(X$p_py - X$p_mf)), cor(X$p_py, X$p_mf)))
