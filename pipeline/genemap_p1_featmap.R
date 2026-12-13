# Paper 1, step 2: per-contrast DE results -> human orthologue gene level (registered: one-to-one orthologues, HGNC HCOP via babelgene).
#   Rscript genemap_p1.R research-data
# Feature -> species gene symbol: arrays via Bioconductor platform .db packages (PROBEID->SYMBOL; probes hitting >1 gene dropped);
#   Ensembl ids via org.*.eg.db (version suffix stripped); symbols kept if official, else unique alias -> official.
# One value per gene per contrast: the feature with the highest mean expression (selection blind to the DE result).
# Species gene -> human: babelgene one-to-one orthologues (both directions unique, support >= 2 sources). Human genes kept as official symbols.
# Output: genemap/LONG.tsv.gz (contrast, species, gene_human, log2fc, se, p, mean_expr, n_stroke, n_control) + genemap/GENEMAP_INDEX.csv (coverage per contrast).
suppressMessages({library(AnnotationDbi); library(data.table); library(babelgene)})
R <- commandArgs(TRUE)[1]; ORTHO <- if (length(commandArgs(TRUE)) > 1) commandArgs(TRUE)[2] else "ensembl"; DED <- if (length(commandArgs(TRUE)) > 2) commandArgs(TRUE)[3] else file.path(R, "de"); O <- if (length(commandArgs(TRUE)) > 3) commandArgs(TRUE)[4] else file.path(R, "genemap"); dir.create(O, showWarnings = FALSE)
de <- fread(file.path(DED, "DE_INDEX.csv"))[status == "ok"]
GPLPKG <- c(GPL1261 = "mouse4302.db", GPL1355 = "rat2302.db", GPL570 = "hgu133plus2.db", GPL6246 = "mogene10sttranscriptcluster.db",
  GPL6247 = "ragene10sttranscriptcluster.db", GPL16570 = "mogene20sttranscriptcluster.db", GPL6885 = "illuminaMousev2.db", GPL6883 = "illuminaHumanv3.db",
  GPL6101 = "illuminaRatv1.db", GPL81 = "mgu74av2.db", GPL85 = "rgu34a.db", GPL341 = "rae230a.db", GPL4134 = "mgug4122a.db", GPL7294 = "rgug4131a.db",
  GPL17586 = "hta20transcriptcluster.db", GPL23038 = "clariomsmousetranscriptcluster.db", GPL23159 = "clariomshumantranscriptcluster.db",
  GPL24242 = "clariomsrattranscriptcluster.db")
ORG <- c("Mus musculus" = "org.Mm.eg.db", "Rattus norvegicus" = "org.Rn.eg.db", "Rattus" = "org.Rn.eg.db", "Homo sapiens" = "org.Hs.eg.db",
  "Macaca mulatta" = "org.Mmu.eg.db", "Macaca fascicularis" = "org.Mmu.eg.db")
BABELSP <- c("Mus musculus" = "Mus musculus", "Rattus norvegicus" = "Rattus norvegicus", "Rattus" = "Rattus norvegicus", "Macaca mulatta" = "Macaca mulatta", "Macaca fascicularis" = "Macaca mulatta")
BABEL <- c("Mus musculus" = 10090, "Rattus norvegicus" = 10116, "Rattus" = 10116, "Macaca mulatta" = 9544, "Macaca fascicularis" = 9544)  # M. fascicularis uses rhesus orthologues (same genus; stated in Methods)
gpl_of <- function(acc) {  # platform id(s) from the series-matrix header(s) used by the loader
  f <- list.files(file.path(R, "P1-GEO", acc), pattern = "series_matrix", full.names = TRUE)
  unique(unlist(lapply(f, function(x) { l <- readLines(gzfile(x), n = 200); gsub('"', "", unlist(strsplit(sub("^!(Series|Sample)_platform_id\t", "", grep("^!(Series|Sample)_platform_id", l, value = TRUE)), "\t"))) })))
}
uniq_map <- function(db, keys, from, to = "SYMBOL") {  # keys -> unique target; ambiguous (1 key -> >1 target) dropped
  dbo <- get(db, envir = asNamespace(db)); if (!from %in% AnnotationDbi::keytypes(dbo)) return(setNames(character(0), character(0))); k <- intersect(unique(keys), AnnotationDbi::keys(dbo, from)); if (!length(k)) return(setNames(character(0), character(0)))
  m <- suppressMessages(AnnotationDbi::select(dbo, keys = k, columns = to, keytype = from))
  m <- m[!is.na(m[[to]]), ]; amb <- unique(m[[from]][duplicated(m[[from]])]); m <- m[!m[[from]] %in% amb, ]; setNames(m[[to]], m[[from]])
}
orth_cache <- list()
CSP <- c("Mus musculus" = "mus_musculus", "Rattus norvegicus" = "rattus_norvegicus", "Rattus" = "rattus_norvegicus", "Macaca mulatta" = "macaca_mulatta", "Macaca fascicularis" = "macaca_fascicularis")
COMPARA <- NULL; IDS <- NULL; TXM <- NULL; OIALL <- NULL
orth <- function(sp, method = ORTHO) {  # species symbol -> human symbol, one-to-one only. Registered primary: Ensembl Compara 116 ortholog_one2one; sensitivity: HCOP (babelgene)
  key <- paste(sp, method); if (!is.null(orth_cache[[key]])) return(orth_cache[[key]])
  if (method == "ensembl") {
    if (is.null(COMPARA)) {  # Ensembl stores each pair once: human-first file (rat, macaques, ...) + mouse-first file (human-mouse); unified as gene_stable_id = human
      cols <- c("gene_stable_id", "species", "homology_type", "homology_gene_stable_id", "homology_species")
      h <- fread(file.path(R, "annotation", "Compara.116.protein_default.homologies.human.tsv.gz"), select = cols)[homology_type == "ortholog_one2one" & species == "homo_sapiens"]
      m <- fread(file.path(R, "annotation", "Compara.116.protein_default.homologies.mouse.tsv.gz"), select = cols)[homology_type == "ortholog_one2one" & homology_species == "homo_sapiens"]
      m <- m[, .(gene_stable_id = homology_gene_stable_id, species = "homo_sapiens", homology_type, homology_gene_stable_id = gene_stable_id, homology_species = species)]
      COMPARA <<- unique(rbind(h, m)); stopifnot(all(c("mus_musculus", "rattus_norvegicus", "macaca_mulatta", "macaca_fascicularis") %in% COMPARA$homology_species)) }
    if (is.null(IDS)) IDS <<- unique(rbindlist(lapply(list.files(file.path(R, "annotation"), pattern = "_ids\\.tsv\\.gz$", full.names = TRUE), fread))[, .(gene_id, gene_name, projection_parent_gene)])
    nm <- unique(IDS[gene_name != "", .(gene_id, gene_name)])
    hn <- setNames(nm$gene_name, nm$gene_id)
    o <- COMPARA[homology_species == CSP[[sp]], .(symbol = hn[homology_gene_stable_id], human_symbol = hn[gene_stable_id])][!is.na(symbol) & !is.na(human_symbol)]
  } else {
    db <- get(ORG[[sp]], envir = asNamespace(ORG[[sp]]))
    o <- unique(as.data.table(babelgene::orthologs(genes = AnnotationDbi::keys(db, "SYMBOL"), species = BABELSP[[sp]], human = FALSE, min_support = 2, top = FALSE))[, .(symbol, human_symbol)])
  }
  o <- unique(o); o <- o[!symbol %in% symbol[duplicated(symbol)] & !human_symbol %in% human_symbol[duplicated(human_symbol)]]
  orth_cache[[key]] <<- setNames(o$human_symbol, o$symbol); orth_cache[[key]]
}
PKGS <- list("Mus musculus" = c("mouse4302.db", "mogene10sttranscriptcluster.db", "mogene20sttranscriptcluster.db", "illuminaMousev2.db", "mgu74av2.db", "mgug4122a.db", "clariomsmousetranscriptcluster.db"),
  "Rattus norvegicus" = c("rat2302.db", "ragene10sttranscriptcluster.db", "illuminaRatv1.db", "rgu34a.db", "rae230a.db", "rgug4131a.db", "clariomsrattranscriptcluster.db"),
  "Homo sapiens" = c("hgu133plus2.db", "illuminaHumanv3.db", "hta20transcriptcluster.db", "clariomshumantranscriptcluster.db"))
PKGS[["Rattus"]] <- PKGS[["Rattus norvegicus"]]
gpl_table <- function(g) {  # GEO platform table -> list(ids = all probe ids, sym = probe -> symbol (or Ensembl gene id when no symbol)); NULL if unusable
  f <- file.path(R, "annotation", paste0(g, "_full.soft")); if (!file.exists(f) || file.size(f) < 1000) return(NULL)
  l <- readLines(f, warn = FALSE); b <- grep("^!platform_table_begin", l); e <- grep("^!platform_table_end", l); if (!length(b)) return(NULL)
  t <- fread(text = l[(b + 1):(e - 1)], sep = "\t", quote = "", fill = TRUE, colClasses = "character")
  col <- intersect(c("GENE_SYMBOL", "Gene Symbol", "Gene_Symbol", "GeneSymbol", "Symbol", "SYMBOL", "GENE", "ORF", "gene_assignment"), names(t))[1]; if (is.na(col)) return(NULL)
  v <- t[[col]]; if (col == "gene_assignment") v <- trimws(sapply(strsplit(v, "//"), function(x) if (length(x) > 1) x[2] else NA))
  v <- trimws(v); v[is.na(v) | v %in% c("", "---") | grepl("///|[ ;,|]", v)] <- NA  # probes annotated to more than one gene are dropped
  ens <- intersect(c("ENSEMBL_ID", "Ensembl", "ENSEMBL"), names(t))[1]
  if (!is.na(ens)) { e1 <- sub("[|,; ].*$", "", t[[ens]]); e1 <- sub("\\.\\d+$", "", e1)
    if (any(grepl("^ENS[A-Z]*T\\d{11}$", e1))) { if (is.null(TXM)) { x <- rbindlist(lapply(list.files(file.path(R, "annotation"), pattern = "_ids\\.tsv\\.gz$", full.names = TRUE), fread))[transcript_id != ""]
        TXM <<- setNames(x$gene_id, x$transcript_id) }; tg <- unname(TXM[e1]); e1 <- ifelse(is.na(tg), e1, tg) }  # platform lists transcripts (e.g. old ENSMMUT) -> gene
    use <- grepl("^ENS[A-Z]*G\\d{11}$", e1); v[use] <- e1[use] }  # Ensembl gene id preferred (direct one-to-one orthologue), symbol otherwise
  ok <- !is.na(v); list(ids = t$ID, sym = setNames(v[ok], t$ID[ok]))
}
ENSN <- NULL
ens_names <- function() {  # Ensembl release-116 gene_id -> gene_name, all species (+ strain genes via projection parent)
  if (is.null(ENSN)) { f <- list.files(file.path(R, "annotation"), pattern = "_ids\\.tsv\\.gz$", full.names = TRUE); x <- rbindlist(lapply(f, fread))[gene_name != "" | projection_parent_gene != ""]
    x <- unique(x[, .(gene_id, gene_name, projection_parent_gene)]); par <- setNames(x$gene_name, x$gene_id); x[gene_name == "" & projection_parent_gene != "", gene_name := par[projection_parent_gene]]
    x <- x[!is.na(gene_name) & gene_name != ""]; ENSN <<- setNames(x$gene_name, x$gene_id) }
  ENSN
}
oid_cache <- list()
orth_id <- function(sp) {  # species Ensembl gene id (strain ids via projection parent) -> human symbol, Ensembl one-to-one; used when input ids are Ensembl
  if (sp == "Homo sapiens") { e <- ens_names(); return(e) }
  if (!is.null(oid_cache[[sp]])) return(oid_cache[[sp]])
  if (is.null(COMPARA)) orth(sp, "ensembl")
  if (is.null(IDS)) IDS <<- unique(rbindlist(lapply(list.files(file.path(R, "annotation"), pattern = "_ids\\.tsv\\.gz$", full.names = TRUE), fread))[, .(gene_id, gene_name, projection_parent_gene)])
  x <- IDS; hn <- setNames(x$gene_name, x$gene_id)
  o <- COMPARA[homology_species == CSP[[sp]]]; o <- o[!homology_gene_stable_id %in% homology_gene_stable_id[duplicated(homology_gene_stable_id)] & !gene_stable_id %in% gene_stable_id[duplicated(gene_stable_id)]]
  m <- setNames(hn[o$gene_stable_id], o$homology_gene_stable_id); m <- m[!is.na(m) & m != ""]
  pp <- unique(x[projection_parent_gene != "", .(gene_id, projection_parent_gene)]); m <- c(m, setNames(m[pp$projection_parent_gene], pp$gene_id)); oid_cache[[sp]] <<- m[!is.na(m)]; oid_cache[[sp]]
}
probe_symbols <- function(ids, sp, acc) {  # best-matching annotation by probe-id overlap (package or GEO platform table)
  best <- list(ov = 0)
  # the winning annotation's mapping is computed immediately (a stored closure would capture the loop variable by reference: bug fixed 2026-11-17)
  for (p in PKGS[[sp]]) { suppressMessages(library(p, character.only = TRUE)); k <- AnnotationDbi::keys(get(p, envir = asNamespace(p)), "PROBEID"); ov <- mean(ids %in% k)
    if (ov > best$ov) best <- list(ov = ov, src = p, sym = uniq_map(p, ids, "PROBEID")) }
  for (g in gpl_of(acc)) { m <- gpl_table(g); if (is.null(m)) next; ov <- mean(ids %in% m$ids); if (ov > best$ov) best <- list(ov = ov, src = g, sym = m$sym[ids[ids %in% names(m$sym)]]) }
  if (best$ov < 0.5) return(list(sym = setNames(character(0), character(0)), src = sprintf("no annotation (best overlap %.0f%%)", 100 * best$ov)))
  list(sym = best$sym, src = sprintf("%s (%.0f%% probes)", best$src, 100 * best$ov))
}
long <- list(); idx <- list()
for (i in seq_len(nrow(de))) {
  r <- de[i]; d <- fread(file.path(DED, paste0(r$contrast, ".tsv.gz"))); d[, gene := as.character(gene)]; nfeat <- nrow(d)
  sp <- r$species; ids <- d$gene
  im <- file.path(R, "annotation", paste0("idmap_", r$accession, ".tsv"))  # author-provided id -> symbol table (used first, documented per dataset)
  if (file.exists(im)) { t <- fread(im); t <- t[!feature %in% feature[duplicated(feature)]]; sym <- setNames(t$symbol, t$feature)[ids]; sym <- sym[!is.na(sym)]; note <- "author annotation (idmap)"
  } else if (r$id_type == "probe") { pr <- probe_symbols(ids, sp, r$accession); sym <- pr$sym; note <- pr$src
  } else if (mean(grepl("^ENS[A-Z]*G\\d{11}$|^MGP_", ids)) > .3) { en <- ens_names(); sym <- ifelse(is.na(en[ids]) | en[ids] == "", ids, en[ids]); names(sym) <- ids; note <- "Ensembl 116 gene names"  # novel StringTie ids (MSTRG/STRG) have no gene and drop out; (+ archived release-104 Rnor_6.0 names for retired rat ids); unnamed genes keep their id (direct orthologue lookup below)
  } else if (mean(grepl("^[NX][MR]_\\d+", ids)) > .5) { k <- sub("\\.\\d+$", "", ids); sym <- uniq_map(ORG[[sp]], k, "REFSEQ"); names(sym) <- ids[match(names(sym), k)]; note <- "RefSeq via org db"
  } else { db <- get(ORG[[sp]], envir = asNamespace(ORG[[sp]])); off <- AnnotationDbi::keys(db, "SYMBOL")
    al <- uniq_map(ORG[[sp]], setdiff(ids, off), "ALIAS"); sym <- c(setNames(intersect(ids, off), intersect(ids, off)), al); note <- "official symbol / unique alias" }
  d[, sym := unname(sym[gene])]; d <- d[!is.na(sym) & is.finite(log2fc) & is.finite(se) & se > 0]
  if (grepl("^DESeq2", r$method)) d <- d[mean_expr >= 10]  # low-count filter (mean normalised count >= 10): unstable log2FC of near-zero genes kept out of the meta-analysis
  d <- d[order(-mean_expr)][!duplicated(sym)]  # highest-expressed feature per gene (NA mean_expr last)
  if (sp == "Homo sapiens") d[, gene_human := ifelse(grepl("^ENSG\\d{11}$", sym), unname(ens_names()[sym]), sym)]
  else if (ORTHO == "ensembl") {  # Ensembl one-to-one: by gene id (ids are species-unique, so a rhesus array on M. fascicularis samples resolves via rhesus), else by name
    if (is.null(OIALL)) OIALL <<- unlist(lapply(unique(CSP), function(x) orth_id(names(CSP)[match(x, CSP)])))
    os <- orth(sp); d[, gene_human := fcoalesce(unname(OIALL[gene]), unname(OIALL[sym]), unname(os[sym]))] }
  else d[, gene_human := unname(orth(sp)[sym])]
  d <- d[!is.na(gene_human) & gene_human != ""][!duplicated(gene_human)]
  if (nzchar(Sys.getenv("P1_FEATMAP"))) { dir.create(file.path(O, "featmap"), showWarnings = FALSE); fwrite(d[, .(feature = gene, gene_human)], file.path(O, "featmap", paste0(r$contrast, ".tsv.gz")), sep = "\t") }  # feature -> human gene actually used (input of the cell-type layer, Amendment 2)
  long[[i]] <- d[, .(contrast = r$contrast, species = sp, gene_human, log2fc, se, p, mean_expr, n_stroke = r$n_stroke, n_control = r$n_control)]
  idx[[i]] <- data.table(contrast = r$contrast, species = sp, features = nfeat, mapped = length(sym), genes_human = nrow(d), note = note)
}
L <- rbindlist(long); I <- rbindlist(idx)
stopifnot(!anyDuplicated(L[, .(contrast, gene_human)]), all(L$se > 0))
sfx <- if (ORTHO == "ensembl") "" else "_HCOP"; fwrite(L, file.path(O, paste0("LONG", sfx, ".tsv.gz")), sep = "\t"); fwrite(I, file.path(O, paste0("GENEMAP_INDEX", sfx, ".csv")))
cat("GENEMAP_DONE", ORTHO, " contrasts", uniqueN(L$contrast), "of", nrow(de), "| rows", nrow(L), "| median human genes/contrast", median(I$genes_human), "| unmapped contrasts", sum(I$genes_human == 0), "\n")
