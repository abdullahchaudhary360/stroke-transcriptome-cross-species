# Paper 1 - cell-type layer (OSF Amendment 2, 1 Dec 2026): marker-based relative cell-type proportions per sample
# (BRETIGEA 1.0.3 brainCells, SVD, top 50 markers per cell type, combined human+mouse panel) in every brain dataset,
# then the standardised stroke-vs-control difference (Hedges g) per dataset and cell type.
#   Rscript deconv_p1.R research-data F:\research-data\kit\BRETIGEA_1.0.3.tar.gz
# Reads de/DE_INDEX.csv, de/expr/<contrast>.tsv.gz (exact DE input), genemap_featmap/featmap/<contrast>.tsv.gz.
# Writes meta_out/DECONV_SPV_EFFECTS.csv and DECONV_SPV_SAMPLES.csv.
suppressMessages(library(data.table))
a <- commandArgs(TRUE); R <- a[1]
if (!requireNamespace("BRETIGEA", quietly = TRUE)) install.packages(a[2], repos = NULL, type = "source")
suppressMessages(library(BRETIGEA))
hedges <- function(x, y) { n1 <- length(x); n2 <- length(y); if (n1 < 2 || n2 < 2) return(c(NA, NA))
  sp <- sqrt(((n1 - 1) * var(x) + (n2 - 1) * var(y)) / (n1 + n2 - 2)); if (!is.finite(sp) || sp == 0) return(c(NA, NA))
  d <- (mean(x) - mean(y)) / sp; J <- 1 - 3 / (4 * (n1 + n2) - 9); c(J * d, J^2 * ((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)))) }
stopifnot(abs(hedges(c(2, 3, 4), c(0, 1, 2))[1] - 2 * (1 - 3 / 15)) < 1e-12)   # d = 2, J = 0.8 -> g = 1.6
CT <- c(ast = "astrocyte", end = "endothelial", mic = "myeloid", neu = "neuronal", oli = "oligodendrocyte", opc = "opc")
mk <- as.data.table(markers_df_brain); mk[, rank := seq_len(.N), by = cell]; mk <- mk[rank <= 50]
de <- fread(file.path(R, "de", "DE_INDEX.csv"))[status == "ok" & tissue == "brain"]
eff <- list(); smp <- list()
for (i in seq_len(nrow(de))) { r <- de[i]
  res <- tryCatch({
    X <- fread(file.path(R, "de", "expr", paste0(r$contrast, ".tsv.gz"))); feat <- as.character(X[[1]]); M <- as.matrix(X[, -1]); storage.mode(M) <- "double"
    fm <- fread(file.path(R, "genemap_featmap", "featmap", paste0(r$contrast, ".tsv.gz"))); fm[, feature := as.character(feature)]
    k <- match(fm$feature, feat); ok <- !is.na(k); M <- M[k[ok], , drop = FALSE]; rownames(M) <- fm$gene_human[ok]
    if (grepl("^DESeq2", r$method)) M <- log2(t(t(M) / colSums(M, na.rm = TRUE)) * 1e6 + 1)   # counts -> log2 CPM
    M <- M[rowSums(!is.finite(M)) == 0, , drop = FALSE]; M <- M[apply(M, 1, sd) > 0, , drop = FALSE]
    ns <- r$n_stroke; nc <- r$n_control; stopifnot(ncol(M) == ns + nc)
    S <- brainCells(M, nMarker = 50, species = "combined", method = "SVD"); S <- as.matrix(S)
    grp <- c(rep("stroke", ns), rep("control", nc)); o <- list()
    for (ct in colnames(S)) { g <- intersect(mk[cell == ct, markers], rownames(M)); v <- S[, ct]
      m <- colMeans(t(scale(t(M[g, , drop = FALSE]))), na.rm = TRUE); if (is.finite(cor(v, m)) && cor(v, m) < 0) v <- -v   # sign: higher = more marker expression
      S[, ct] <- v; h <- hedges(v[grp == "stroke"], v[grp == "control"])
      o[[ct]] <- data.table(contrast = r$contrast, accession = r$accession, species = r$species, phase = r$phase, n_stroke = ns, n_control = nc, method = r$method,
                            cell_type = CT[[ct]], g = h[1], var_g = h[2], markers_present = length(g), note = "") }
    list(rbindlist(o), data.table(contrast = r$contrast, sample = colnames(M), group = grp, as.data.table(S)))
  }, error = function(e) list(data.table(contrast = r$contrast, accession = r$accession, species = r$species, phase = r$phase, n_stroke = r$n_stroke, n_control = r$n_control, method = r$method,
                                         cell_type = NA_character_, g = NA_real_, var_g = NA_real_, markers_present = NA_integer_, note = substr(conditionMessage(e), 1, 150)), NULL))
  eff[[i]] <- res[[1]]; if (!is.null(res[[2]])) smp[[i]] <- res[[2]]
  if (i %% 25 == 0) cat(i, "of", nrow(de), "\n")
}
E <- rbindlist(eff, fill = TRUE); fwrite(E, file.path(R, "meta_out", "DECONV_SPV_EFFECTS.csv")); fwrite(rbindlist(smp, fill = TRUE), file.path(R, "meta_out", "DECONV_SPV_SAMPLES.csv"))
cat("DECONV_DONE contrasts", nrow(de), "| with estimates", uniqueN(E[!is.na(g), contrast]), "| failed", uniqueN(E[note != "", contrast]), "\n"); print(E[note != "", .N, by = note][order(-N)][1:5])
