# probe -> symbol for GPL30293 protein-coding probes: RefSeq mRNA via org.Rn.eg.db, Ensembl transcript via the release-116 id table; ambiguous ids dropped
suppressMessages({library(AnnotationDbi); library(org.Rn.eg.db); library(data.table)})
p <- fread("restored/new/GSE178439_pc.tsv", header = FALSE, col.names = c("feature", "acc")); p[, acc := sub("[.][0-9]+$", "", acc)]
m <- as.data.table(AnnotationDbi::select(org.Rn.eg.db, unique(p[!startsWith(acc, "ENS")]$acc), "SYMBOL", "REFSEQ")); setnames(m, c("acc", "symbol"))
f <- list.files("research-data/annotation", pattern = "rattus.*_ids[.]tsv[.]gz$", full.names = TRUE, ignore.case = TRUE); cat(f, "\n"); e <- unique(rbindlist(lapply(f, fread))[gene_name != "", .(acc = transcript_id, symbol = gene_name)])
m <- unique(rbind(m, e))[!is.na(symbol)]; m <- m[!acc %in% acc[duplicated(acc)]]; o <- merge(p, m, by = "acc")[, .(feature, symbol)]
cat("probes", nrow(p), "mapped", nrow(o), "genes", uniqueN(o$symbol), "\n"); fwrite(o, "research-data/annotation/idmap_GSE178439.tsv", sep = "\t")
