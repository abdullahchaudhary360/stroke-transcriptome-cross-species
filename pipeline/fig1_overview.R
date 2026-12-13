# Paper 1, Figure 1 (study design and data) + Extended Data QC figure. Every number is read from pipeline outputs.
#   Rscript fig1_overview.R research-data     (run f1data.py first -> figures/fig1_contrasts.tsv, fig1_species.tsv)
# Design references: species silhouettes + n (Bakken et al. Nature 2021 Fig 1d), pipeline with counts (Gandal et al. Science 2018 Fig 1B),
# data landscape as a count matrix (improves Rust, J Inflamm 2023 Fig 1B). Silhouettes: PhyloPic, CC0 (Arcadia Science; M. Schmitz; T. M. Keesey).
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(grid)})
R <- commandArgs(TRUE)[1]; O <- file.path(R, "figures")
SPL <- c("Human", "Macaque", "Rat", "Mouse"); COL <- c(Human = "#4059AD", Macaque = "#B5677C", Rat = "#2A9D8F", Mouse = "#E9A23B"); GRP <- c(stroke = "#D1495B", control = "#30638E")
INK <- "#1F2933"; SOFT <- "#F4F5F7"; MID <- "#9AA5B1"
sp4 <- function(x) fifelse(grepl("^Homo", x), "Human", fifelse(grepl("^Macaca", x), "Macaque", fifelse(grepl("^Rattus", x), "Rat", "Mouse")))
th <- theme_void(base_size = 7, base_family = "Arial") + theme(plot.tag = element_text(size = 9, face = "bold", colour = INK), plot.tag.position = c(0, 1), text = element_text(colour = INK), plot.margin = margin(4, 4, 4, 4))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
icon <- function(name, col) {  # CC0 silhouette recoloured
  a <- rsvg::rsvg(file.path(O, "icons", paste0(name, ".svg")), width = 600); rgb <- col2rgb(col) / 255
  m <- array(0, dim(a)); for (i in 1:3) m[, , i] <- rgb[i]; m[, , 4] <- a[, , 4]; rasterGrob(m, interpolate = TRUE)
}
C <- fread(file.path(O, "fig1_contrasts.tsv")); S <- fread(file.path(O, "fig1_species.tsv")); P <- fread(file.path(O, "PRISMA-COUNTS.csv")); GI <- fread(file.path(R, "genemap", "GENEMAP_INDEX.csv"))
C[, sp := factor(sp4(species), SPL)]; S[, sp := factor(sp4(species), SPL)]
S4 <- S[, .(datasets = sum(datasets), contrasts = sum(contrasts), samples = sum(unique_samples)), by = sp][order(sp)]
an <- C[status == "analysed"]; stopifnot(sum(S4$contrasts) == nrow(an)); an[, tissue := fifelse(tissue == "blood", "blood", "brain")]
fwrite(an[order(sp, tissue, accession), .(species = sp, tissue, phase, dataset = accession, comparison = contrast, n_stroke, n_control, platform)], file.path(O, "SuppTable1_datasets.csv"))
# ---- a: species, phylogeny, numbers
xs <- c(Human = 1, Macaque = 2, Rat = 3, Mouse = 4); T <- c(hm = 28.9, rm = 13.3, root = 83.5)  # TimeTree 5 (Mya)
yb <- 0.86; sc <- function(t) yb + 0.115 * sqrt(t / T["root"])  # tree height (sqrt scale for legibility)
seg <- data.table(x = c(1, 2, 1, 3, 4, 3, 1.5, 3.5, 1.5), xend = c(1, 2, 2, 3, 4, 4, 1.5, 3.5, 3.5),
  y = c(yb, yb, sc(T["hm"]), yb, yb, sc(T["rm"]), sc(T["hm"]), sc(T["rm"]), sc(T["root"])), yend = c(sc(T["hm"]), sc(T["hm"]), sc(T["hm"]), sc(T["rm"]), sc(T["rm"]), sc(T["rm"]), sc(T["root"]), sc(T["root"]), sc(T["root"])))
lab <- data.table(x = c(1.5, 3.5, 2.5) - c(.05, .05, 0), hj = c(1, 1, .5), y = c(sc(T["hm"]), sc(T["rm"]), sc(T["root"])) + .012, l = sprintf("%.0f million years", c(T["hm"], T["rm"], T["root"])))
pa <- ggplot() + geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), colour = MID, linewidth = .35, lineend = "round") +
  geom_text(data = lab, aes(x, y, label = l, hjust = hj), size = 5.5 / .pt, colour = "#52606D", family = "Arial", vjust = 0) + coord_cartesian(xlim = c(.45, 4.55), ylim = c(-.05, 1.03), expand = FALSE, clip = "off") + th
ic <- c(Human = "human", Macaque = "macaque", Rat = "rat", Mouse = "mouse"); wd <- c(Human = .17, Macaque = .33, Rat = .36, Mouse = .30)
for (s in SPL) pa <- pa + annotation_custom(icon(ic[[s]], COL[[s]]), xmin = xs[[s]] - wd[[s]], xmax = xs[[s]] + wd[[s]], ymin = .50, ymax = .83)
nm <- c(Human = "Human", Macaque = "Macaque", Rat = "Rat", Mouse = "Mouse"); sci <- c(Human = "Homo sapiens", Macaque = "Macaca mulatta, M. fascicularis", Rat = "Rattus norvegicus", Mouse = "Mus musculus")
st <- S4[, .(x = xs[as.character(sp)], sp, name = nm[as.character(sp)], sci = sci[as.character(sp)], big = fmt(samples), l2 = sprintf("%s datasets  ·  %s comparisons", fmt(datasets), fmt(contrasts)))]
tb <- an[, .(n = uniqueN(accession)), by = .(sp, tis = fifelse(tissue == "blood", "blood", "brain"))]; tb <- dcast(tb, sp ~ tis, value.var = "n", fill = 0)[, x := xs[as.character(sp)]]
pa <- pa + annotate("text", x = 4.5, y = 1.0, label = "time since last common ancestor (TimeTree 5)", hjust = 1, size = 5 / .pt, colour = "#52606D", family = "Arial", fontface = "italic")
for (i in seq_len(nrow(tb))) pa <- pa + annotation_custom(icon("brain", "#7B8794"), xmin = tb$x[i] - .30, xmax = tb$x[i] - .20, ymin = -.035, ymax = .025) + annotation_custom(icon("blood", "#C0392B"), xmin = tb$x[i] + .06, xmax = tb$x[i] + .11, ymin = -.035, ymax = .025)
pa <- pa + geom_text(data = tb, aes(x - .18, -.005, label = sprintf("brain: %d", brain)), hjust = 0, size = 5.6 / .pt, colour = INK, family = "Arial") + geom_text(data = tb, aes(x + .13, -.005, label = sprintf("blood: %d", blood)), hjust = 0, size = 5.6 / .pt, colour = INK, family = "Arial")
pa <- pa + geom_text(data = st, aes(x, .44, label = name, colour = sp), fontface = "bold", size = 8.5 / .pt, family = "Arial") + geom_text(data = st, aes(x, .375, label = sci), fontface = "italic", size = 5.5 / .pt, colour = MID, family = "Arial") +
  geom_text(data = st, aes(x, .25, label = big, colour = sp), fontface = "bold", size = 15 / .pt, family = "Arial") + geom_text(data = st, aes(x, .145, label = "samples"), size = 6 / .pt, colour = INK, family = "Arial") +
  geom_text(data = st, aes(x, .06, label = l2), size = 6 / .pt, colour = INK, family = "Arial") + scale_colour_manual(values = COL, guide = "none")
# ---- b: pipeline ribbon with counts
steps <- data.table(i = 1:6, top = c(fmt(P[stage == "records_screened", as.integer(count)]), fmt(uniqueN(C$accession)), fmt(nrow(C)), fmt(nrow(an)), fmt(round(median(GI$genes_human))), fmt(uniqueN(an$accession))),
  lab = c("records\nscreened", "eligible GEO\ndatasets", "stroke-vs-control\ncomparisons", "comparisons passed\n3 quality gates", "human-equivalent genes\nper comparison", "datasets in the\nmeta-analysis"),
  sub = c("GEO · ArrayExpress ·\nliterature mining", "focal ischaemia,\nbrain or blood", "one per dataset,\ntissue and phase", "labels · outliers ·\ndata quality", "Ensembl one-to-one\n(median)", "random effects,\nper species × phase"))
chev <- rbindlist(lapply(1:6, function(i) data.table(i = i, x = c(i - .47, i + .40, i + .50, i + .40, i - .47, i - .37), y = c(.98, .98, .5, .02, .02, .5))))
pb <- ggplot() + geom_polygon(data = chev, aes(x, y, group = i, fill = i), colour = "white", linewidth = .6) + scale_fill_gradient(low = "#DCE3EA", high = "#8FA3B5", guide = "none") +
  geom_text(data = steps, aes(i + .03, .74, label = top), fontface = "bold", size = 12 / .pt, colour = INK, family = "Arial") + geom_text(data = steps, aes(i + .03, .47, label = lab), size = 6 / .pt, lineheight = .9, colour = INK, family = "Arial") +
  geom_text(data = steps, aes(i + .03, .19, label = sub), size = 5 / .pt, lineheight = .9, colour = "#52606D", family = "Arial") + coord_cartesian(xlim = c(.5, 6.55), ylim = c(0, 1), expand = FALSE) + th
# ---- c: data landscape (species x tissue x phase), bubble = analysed contrasts
an[, tis := factor(fifelse(tissue == "blood", "Blood", "Brain"), c("Brain", "Blood"))]; an[, ph := factor(fifelse(phase %in% c("acute", "subacute", "chronic"), phase, "unknown"), c("acute", "subacute", "chronic", "unknown"))]
L <- an[, .N, by = .(sp, tis, ph)]; phl <- c(acute = "Acute\n< 72 h", subacute = "Subacute\n3–14 d", chronic = "Chronic\n> 14 d", unknown = "Time not\nreported")
pc <- ggplot(L, aes(ph, factor(sp, rev(SPL)))) + geom_point(aes(size = N, colour = sp), alpha = .9) + geom_text(aes(label = N), colour = "white", size = 5.5 / .pt, fontface = "bold", family = "Arial") +
  facet_grid(. ~ tis, drop = FALSE) + scale_size(range = c(4.6, 12), guide = "none") + scale_colour_manual(values = COL, guide = "none") + scale_x_discrete(labels = phl, drop = FALSE) + scale_y_discrete(drop = FALSE) +
  theme_minimal(base_size = 7, base_family = "Arial") + theme(panel.grid = element_line(colour = "#E4E7EB", linewidth = .25), axis.title = element_blank(), axis.text = element_text(colour = INK, size = 6.2), strip.text = element_text(face = "bold", size = 7.5, colour = INK),
    panel.spacing = unit(5, "mm"), plot.tag = element_text(size = 9, face = "bold", colour = INK), plot.margin = margin(4, 6, 4, 4))
# ---- d: assay composition per species (100% bars)
an[, assay := factor(fifelse(grepl("single", platform), "Single-cell / nucleus", fifelse(grepl("array", platform), "Microarray", "Bulk RNA-seq")), c("Bulk RNA-seq", "Microarray", "Single-cell / nucleus"))]
A <- an[, .N, by = .(sp, assay)][, p := N / sum(N), by = sp]
pd <- ggplot(A, aes(p, factor(sp, rev(SPL)), fill = assay)) + geom_col(width = .62, colour = "white", linewidth = .4) + geom_text(aes(label = ifelse(p > .035, N, "")), position = position_stack(vjust = .5), size = 5.5 / .pt, colour = "white", fontface = "bold", family = "Arial") +
  scale_fill_manual(values = c("Bulk RNA-seq" = "#6B7A8F", "Microarray" = "#B8C2CC", "Single-cell / nucleus" = "#3A4654"), name = NULL) + scale_x_continuous(labels = scales::percent, expand = c(0, 0)) + labs(x = "Share of comparisons", y = NULL) +
  theme_minimal(base_size = 7, base_family = "Arial") + theme(panel.grid = element_blank(), axis.text = element_text(colour = INK, size = 6.2), axis.title.x = element_text(size = 6.5, colour = INK), legend.position = "top", legend.key.size = unit(2.6, "mm"),
    legend.text = element_text(size = 6), legend.margin = margin(0, 0, -4, 0), plot.tag = element_text(size = 9, face = "bold", colour = INK), plot.margin = margin(4, 8, 4, 6))
fig <- pa / pb / (pc + pd + plot_layout(widths = c(1.55, 1))) + plot_layout(heights = c(1.35, .62, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(O, "Fig1_study_design.pdf"), fig, width = 180, height = 168, units = "mm", device = cairo_pdf); ggsave(file.path(O, "Fig1_study_design.png"), fig, width = 180, height = 168, units = "mm", dpi = 300, bg = "white")
# ================= Extended Data: quality control in one figure =================
COL <- c(Human = "#22303C", Macaque = "#8E6BBF", Rat = "#1B9E8F", Mouse = "#E39A2D")  # from here on the species colours of the main figures (SP in figs_p1.py)
de <- fread(file.path(R, "de", "DE_INDEX.csv"))[status == "ok"]; qc <- fread(file.path(R, "qc", "QC_LOG.csv")); g3 <- fread(file.path(R, "qc", "GATE3.csv"))
f <- list.files(file.path(R, "de", "qc_metrics"), full.names = TRUE); f <- f[sub("\\.tsv$", "", basename(f)) %in% de$contrast]
M <- rbindlist(lapply(f, function(x) fread(x)[, contrast := sub("\\.tsv$", "", basename(x))])); M <- merge(M, de[, .(contrast, sp = factor(sp4(species), SPL))], by = "contrast")
SUB <- "#52606D"
tc <- theme_classic(base_size = 7, base_family = "Arial") + theme(axis.line = element_line(linewidth = .3, colour = INK), axis.ticks = element_line(linewidth = .3, colour = INK), axis.text = element_text(colour = INK, size = 6), text = element_text(colour = INK),
  plot.tag = element_text(size = 8, face = "bold", colour = INK), strip.background = element_blank(), strip.text = element_text(size = 6.2, colour = INK, hjust = 0), legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = 6))
# a: fate of all registered contrasts (one bar)
C[, fate := factor(fifelse(status == "analysed", "Analysed", fifelse(reason == "review_exclusion", "Removed at review (reason logged)", "Excluded by a QC gate")), c("Analysed", "Removed at review (reason logged)", "Excluded by a QC gate"))]
Fa <- C[, .N, by = fate][order(fate)][, `:=`(x1 = cumsum(N), x0 = cumsum(N) - N)]
qa <- ggplot(Fa) + geom_rect(aes(xmin = x0, xmax = x1, ymin = 0, ymax = 1, fill = fate), colour = "white", linewidth = .6) + geom_text(aes((x0 + x1) / 2, .5, label = N, colour = fate), fontface = "bold", size = 8 / .pt, family = "Arial", show.legend = FALSE) +
  scale_fill_manual(values = c("#17616B", "#CFD6DD", "#D9A441"), name = NULL) + scale_colour_manual(values = c("white", INK, INK), guide = "none") + scale_x_continuous(expand = c(0, 0), breaks = c(0, 50, 100, 150, 200, nrow(C))) +
  labs(x = sprintf("Stroke-vs-control comparisons (n = %d)", nrow(C))) + tc +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(), legend.position = "top", legend.margin = margin(0, 0, -5, 0))
# b: sample-to-sample agreement (Gate 3 statistic) per species
g3 <- merge(g3, de[, .(contrast, sp = factor(sp4(species), SPL))], by = "contrast"); g3[, kind := fifelse(gate3 == "pass", "Expression data", "Ratio arrays (rule not applicable)")]
qb <- ggplot(g3, aes(sp, median_pairwise_r)) + geom_hline(yintercept = .5, linetype = "22", colour = "#D1495B", linewidth = .35) +
  geom_text(data = data.table(sp = factor("Human", SPL), median_pairwise_r = .46), label = "Gate 3 threshold", hjust = .5, size = 5.2 / .pt, colour = "#D1495B", family = "Arial") +
  geom_violin(data = g3[gate3 == "pass"], aes(fill = sp), colour = NA, alpha = .22, width = .9, scale = "width") + geom_jitter(aes(colour = sp, shape = kind), width = .16, height = 0, size = .9, alpha = .85) +
  scale_colour_manual(values = COL, guide = "none") + scale_fill_manual(values = COL, guide = "none") + scale_shape_manual(values = c("Expression data" = 16, "Ratio arrays (rule not applicable)" = 4), name = NULL) +
  scale_y_continuous(limits = c(.2, 1), breaks = seq(.25, 1, .25)) + labs(x = NULL, y = "Median pairwise sample\ncorrelation (r)") + tc + theme(legend.position = "top", legend.margin = margin(0, 0, -5, 0))
# d: PCA gallery: the two largest contrasts per species (deterministic choice). One column per species (silhouette on top, panels tinted
#    in the species colour), one small plot per dataset with its own axis titles (share of variance); same scaling and 80% ellipses as before
pick <- de[, .(contrast, sp = factor(sp4(species), SPL), n = n_stroke + n_control)][order(sp, -n, contrast)][, head(.SD, 2), by = sp]
G <- merge(M, pick[, .(contrast)], by = "contrast")
G[, `:=`(x = PC1 / max(abs(PC1)), y = PC2 / max(abs(PC1))), by = contrast]
tp <- theme_void(base_size = 7, base_family = "Arial") + theme(text = element_text(colour = INK), axis.title.x = element_text(size = 5.5, colour = SUB, margin = margin(t = 2)), axis.title.y = element_text(size = 5.5, colour = SUB, angle = 90, margin = margin(r = 2)),
  plot.title = element_text(size = 6.5, face = "bold", colour = INK, hjust = 0, margin = margin(b = 1.2)), plot.subtitle = element_text(size = 5.5, colour = SUB, hjust = 0, margin = margin(b = 2.5)), plot.margin = margin(4, 5, 2, 5),
  legend.text = element_text(size = 6.5, colour = INK), legend.key = element_blank(), legend.key.size = unit(3.4, "mm"), legend.margin = margin(0, 0, 0, 2))
pca1 <- function(cn) {
  d <- G[contrast == cn][order(group)]; s <- as.character(d$sp[1]); L <- max(abs(c(d$x, d$y)))
  p <- ggplot(d, aes(x, y, fill = group)) + geom_hline(yintercept = 0, colour = "white", linewidth = .5) + geom_vline(xintercept = 0, colour = "white", linewidth = .5) +
    stat_ellipse(aes(colour = group), geom = "polygon", alpha = .14, linewidth = .25, level = .8, show.legend = FALSE) + geom_point(shape = 21, colour = "white", stroke = .22, size = 1.45) +
    scale_fill_manual(values = GRP, name = NULL, labels = c(control = "Control", stroke = "Stroke"), limits = c("control", "stroke")) + scale_colour_manual(values = GRP, guide = "none")
  e <- suppressWarnings(ggplot_build(p)$data[[3]]); L <- min(1.5 * L, max(1.12 * L, 1.04 * max(abs(c(e$x, e$y)))))  # frame: all points, and the ellipses whole unless that would shrink the points by more than a third
  p + guides(fill = guide_legend(override.aes = list(size = 2.2))) + coord_equal(xlim = c(-L, L), ylim = c(-L, L), expand = FALSE) +
    labs(title = sub("_p\\d+$", "", cn), subtitle = sprintf("%d stroke, %d control", sum(d$group == "stroke"), sum(d$group == "control")), x = sprintf("PC1 (%.0f%%)", 100 * d$PC1_var[1]), y = sprintf("PC2 (%.0f%%)", 100 * d$PC2_var[1])) +
    tp + theme(panel.background = element_rect(fill = scales::alpha(COL[[s]], .075), colour = NA))
}
hd1 <- function(s) { g <- icon(c(Human = "human", Macaque = "macaque", Rat = "rat", Mouse = "mouse")[[s]], COL[[s]]); g$x <- unit(1, "npc"); g$hjust <- 1  # silhouette right-aligned against the name
  ggplot() + annotation_custom(g, xmin = 0, xmax = .21, ymin = .2, ymax = 1) +
  annotate("text", x = .24, y = .56, label = s, colour = COL[[s]], fontface = "bold", size = 7.5 / .pt, hjust = 0, family = "Arial") + annotate("segment", x = 0, xend = 1, y = .04, yend = .04, colour = COL[[s]], linewidth = .45) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(0, 5, 1, 5)) }
pk <- pick[order(sp)][, rk := seq_len(.N), by = sp]
gal <- wrap_plots(c(lapply(SPL, hd1), lapply(pk[rk == 1, contrast], pca1), lapply(pk[rk == 2, contrast], pca1)), ncol = 4, heights = c(.2, 1, 1)) + plot_layout(guides = "collect") + plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 3, "mm"))) & theme(legend.position = "right", legend.justification = "top")
# c: outlier samples removed
rmv <- qc[check %like% "outlier" & result == "REMOVE", .(removed = length(unlist(strsplit(detail, ";")))), by = contrast]; rmv <- merge(de[, .(contrast, sp = factor(sp4(species), SPL))], rmv, by = "contrast", all.x = TRUE)[is.na(removed), removed := 0L]
D4 <- rmv[, .N, by = .(sp, k = factor(pmin(removed, 2), 0:2, c("None", "1 sample", "2 samples")))]; Dt <- D4[, .(N = sum(N)), by = k]
qd <- ggplot(D4, aes(k, N)) + geom_col(aes(fill = sp), width = .6, colour = "white", linewidth = .3) + geom_text(data = Dt, aes(label = N), vjust = -.5, size = 6 / .pt, fontface = "bold", family = "Arial", colour = INK) + scale_fill_manual(values = COL, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, .12))) + labs(x = "Outlier samples removed (PCA > 3 SD)", y = "Comparisons") + tc + theme(legend.position = c(.78, .7))
edf <- (qa / (qb + qd + plot_layout(widths = c(1.25, 1))) / (wrap_elements(full = gal) + theme(plot.tag = element_text(size = 8, face = "bold", colour = INK, family = "Arial")))) + plot_layout(heights = c(.15, .82, 2.5)) + plot_annotation(tag_levels = "a")
ggsave(file.path(O, "ExtData_Fig1_quality_control.pdf"), edf, width = 180, height = 170, units = "mm", device = cairo_pdf); ggsave(file.path(O, "ExtData_Fig1_quality_control.png"), edf, width = 180, height = 170, units = "mm", dpi = 300, bg = "white")
cat("FIG1_DONE analysed", nrow(an), "| species", paste(S4$sp, S4$contrasts, collapse = " "), "| samples", sum(S4$samples), "\n")
