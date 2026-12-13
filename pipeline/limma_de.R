# Registered limma step (P1): moderated t, stroke vs control; paired designs block on the individual via duplicateCorrelation.
# Rscript limma_de.R expr.tsv meta.tsv out.tsv   (meta columns: sample, group, individual[optional, NA if unpaired])
suppressMessages(library(limma)); a <- commandArgs(TRUE)
e <- as.matrix(read.delim(a[1], row.names = 1, check.names = FALSE)); m <- read.delim(a[2], stringsAsFactors = FALSE)
stopifnot(identical(colnames(e), m$sample))
if (isTRUE(a[4] == "quantile")) e <- normalizeBetweenArrays(e, method = "quantile")  # arrays: joint normalisation (series-matrix values were normalised per submission)
grp <- factor(m$group, levels = c("control", "stroke"))
design <- if ("cov" %in% names(m) && !anyNA(m$cov)) model.matrix(~ factor(m$cov) + grp) else model.matrix(~ grp)  # cov = balanced covariate (e.g. age), fixed effect
j <- ncol(design); stopifnot(colnames(design)[j] == "grpstroke")
if ("individual" %in% names(m) && !anyNA(m$individual)) {
  cf <- tryCatch(duplicateCorrelation(e, design, block = m$individual)$consensus, error = function(x) NA)
  if (is.finite(cf) && abs(cf) < 0.99) fit <- lmFit(e, design, block = m$individual, correlation = cf) else {
    # consensus correlation not estimable (e.g. 2 pairs): individual as a fixed blocking factor (classical paired analysis)
    design <- model.matrix(~ factor(m$individual) + grp); j <- ncol(design); stopifnot(colnames(design)[j] == "grpstroke"); fit <- lmFit(e, design) }
} else fit <- lmFit(e, design)
fit <- eBayes(fit)
p <- fit$p.value[, j]
write.table(data.frame(gene = rownames(e), log2fc = fit$coefficients[, j], se = sqrt(fit$s2.post) * fit$stdev.unscaled[, j],
  stat = fit$t[, j], p = p, fdr = p.adjust(p, "BH"), mean_expr = rowMeans(e)), a[3], sep = "\t", quote = FALSE, row.names = FALSE)
