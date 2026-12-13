# Paper 1 QC figures (Nature style, Arial 6-7 pt, 180 mm): built only from pipeline outputs, no typed numbers.
#   Rscript qc_figures_p1.R research-data
# Out: figures/SuppFig_QC_overview.pdf  (a flow of all registered contrasts by QC outcome; b within-group sample correlation;
#      c PC1 variance and stroke-control separation; d samples removed as outliers)  +  figures/SuppData_PCA_atlas.pdf (one PCA per analysed contrast)
#      + figures/QC_SUMMARY.tsv (the numbers behind every panel).
suppressMessages({library(data.table); library(ggplot2); library(patchwork)})
R <- commandArgs(TRUE)[1]; O <- file.path(R, "figures"); dir.create(O, showWarnings = FALSE)
SP <- c("Homo sapiens" = "#000000", "Macaca" = "#CC79A7", "Rattus norvegicus" = "#009E73", "Mus musculus" = "#E69F00"); GRP <- c(stroke = "#D55E00", control = "#0072B2")
spc <- function(x) ifelse(grepl("^Macaca", x), "Macaca", ifelse(x == "Rattus", "Rattus norvegicus", x))
th <- theme_classic(base_size = 6.5, base_family = "Arial") + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3),
  plot.tag = element_text(size = 8, face = "bold"), legend.key.size = unit(2.5, "mm"), strip.background = element_blank(), strip.text = element_text(face = "italic"))
de <- fread(file.path(R, "de", "DE_INDEX.csv")); qc <- fread(file.path(R, "qc", "QC_LOG.csv")); aset <- fread(file.path(R, "meta", "ANALYSIS_SET.csv"))
# a) every registered contrast -> one outcome (analysed / excluded with reason class / not analysable)
out <- aset[, .(contrast = contrast_id, species = spc(species))]
ok <- de[status == "ok", contrast]
why <- qc[result %in% c("DROP", "FAIL", "MANUAL"), .(reason = check[1]), by = contrast]
out[, outcome := fifelse(contrast %in% ok, "analysed", fifelse(contrast %in% why[reason == "review_exclusion", contrast], "excluded after review", "excluded by QC gate"))]
stopifnot(!anyDuplicated(out$contrast), nrow(out) == nrow(aset))
lv <- rev(c("analysed", "excluded after review", "excluded by QC gate")); tot <- out[, .N, by = outcome]
pa <- ggplot(out[, .N, by = .(species, outcome)], aes(N, factor(outcome, lv), fill = species)) +
  geom_col(width = .7, colour = "black", linewidth = .2) + geom_text(data = tot, aes(N, factor(outcome, lv), label = N), inherit.aes = FALSE, hjust = -.25, size = 6.5 / .pt, family = "Arial") +
  scale_x_continuous(expand = expansion(mult = c(0, .12))) + scale_fill_manual(values = SP, name = NULL) + labs(x = sprintf("Registered contrasts (n = %d)", nrow(out)), y = NULL) +
  th + theme(legend.position = "bottom", legend.text = element_text(face = "italic"))
# b-d) per-contrast metrics on the exact DE input
f <- list.files(file.path(R, "de", "qc_metrics"), full.names = TRUE); f <- f[sub("\\.tsv$", "", basename(f)) %in% ok]
m <- rbindlist(lapply(f, function(x) fread(x)[, contrast := sub("\\.tsv$", "", basename(x))])); m <- merge(m, de[, .(contrast, species = spc(species), method)], by = "contrast")
per <- m[, .(r_own = median(mean_r_own_group), pc1 = PC1_var[1], sep = abs(mean(PC1[group == "stroke"]) - mean(PC1[group == "control"])) / sd(PC1), n = .N), by = .(contrast, species, method)]
pb <- ggplot(per, aes(species, r_own, colour = species)) + geom_jitter(width = .2, size = .6) + geom_boxplot(outlier.shape = NA, fill = NA, colour = "black", linewidth = .25, width = .5) +
  scale_colour_manual(values = SP, guide = "none") + labs(x = NULL, y = "Median within-group sample\ncorrelation (r, expressed genes)") + th + theme(axis.text.x = element_text(face = "italic", angle = 30, hjust = 1))
pc <- ggplot(per, aes(pc1 * 100, sep, colour = species)) + geom_point(size = .7) + scale_colour_manual(values = SP, guide = "none") +
  labs(x = "PC1 variance explained (%)", y = "Stroke-control distance\non PC1 (SD units)") + th
rm <- qc[check %like% "outlier" & result == "REMOVE", .(removed = length(unlist(strsplit(detail, ";")))), by = contrast]
rm <- merge(out[contrast %in% ok], rm, by = "contrast", all.x = TRUE)[, removed := fifelse(is.na(removed), 0L, removed)]
rt <- rm[, .N, by = .(removed = pmin(removed, 3))]
pd <- ggplot(rm[, .N, by = .(species, removed = pmin(removed, 3))], aes(factor(removed, 0:3, c("0", "1", "2", "3+")), N, fill = species)) + geom_col(width = .7, colour = "black", linewidth = .2) +
  geom_text(data = rt, aes(factor(removed, 0:3, c("0", "1", "2", "3+")), N, label = N), inherit.aes = FALSE, vjust = -.4, size = 6.5 / .pt, family = "Arial") + scale_y_continuous(expand = expansion(mult = c(0, .1))) +
  scale_fill_manual(values = SP, guide = "none") + labs(x = "Samples removed per contrast (PCA > 3 SD)", y = "Contrasts") + th
fig <- (pa | pb) / (pc | pd) + plot_annotation(tag_levels = "a")
ggsave(file.path(O, "SuppFig_QC_overview.pdf"), fig, width = 180, height = 120, units = "mm", device = cairo_pdf)
fwrite(merge(per, rm[, .(contrast, removed)], by = "contrast"), file.path(O, "QC_SUMMARY.tsv"), sep = "\t")
# PCA atlas: 20 contrasts per A4 page, ordered by species then contrast
setorder(per, species, contrast); pages <- split(per$contrast, ceiling(seq_along(per$contrast) / 20))
cairo_pdf(file.path(O, "SuppData_PCA_atlas.pdf"), width = 210 / 25.4, height = 297 / 25.4, onefile = TRUE, family = "Arial")
for (pg in pages) {
  ps <- lapply(pg, function(cc) { x <- m[contrast == cc]; ggplot(x, aes(PC1, PC2, colour = group)) + geom_point(size = .9) + scale_colour_manual(values = GRP, guide = "none") +
    labs(title = sprintf("%s  (%d v %d)", cc, sum(x$group == "stroke"), sum(x$group == "control")), x = sprintf("PC1 %.0f%%", 100 * x$PC1_var[1]), y = sprintf("PC2 %.0f%%", 100 * x$PC2_var[1])) +
    th + theme(plot.title = element_text(size = 5.5), axis.text = element_text(size = 4.5)) })
  print(wrap_plots(ps, ncol = 4) + plot_annotation(caption = "Orange = stroke, blue = control. PCA on the 1,000 most variable genes of the exact DE input (after QC removals).", theme = th))
}
invisible(dev.off())
cat("QC_FIGURES_DONE contrasts", nrow(per), "| pages", length(pages), "| registered", nrow(out), "\n")
