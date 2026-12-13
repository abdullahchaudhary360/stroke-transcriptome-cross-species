"""Paper 1: small derived tables that only the figures read.   python figdata_p1.py <root>
Writes into <root>/meta_out: SENS_SUMMARY.csv, CORE_PATHWAYS.csv, GENE_FOREST.csv.
No registered hypothesis is tested here. CORE_PATHWAYS is exploratory (not in the registration) and must be
labelled so wherever it is shown: Fisher exact test of the core genes against the MSigDB Hallmark 2020 sets
(file meta/MSigDB_Hallmark_2020.gmt, downloaded 2026-12-01 from the Enrichr library download,
SHA-256 4275592957a1587652092bb398cf77216fde5b8daa2aedaa0e016f7d10bbdb81)."""
import os, sys, glob
import numpy as np, pandas as pd
from scipy import stats

R = sys.argv[1]; O = os.path.join(R, "meta_out")

# 1. every sensitivity run next to the main run (all-phase strata, mouse and rat)
rows = []
for d in ["meta_out"] + sorted(os.path.basename(p) for p in glob.glob(os.path.join(R, "sens_*"))):
    f = os.path.join(R, d, "CONCORDANCE.csv")
    if os.path.exists(f):
        c = pd.read_csv(f); c = c[c.animal.str.endswith("|all") & c.human.str.endswith("|all") & ~c.animal.str.startswith("Macaca")]
        rows.append(c.assign(run=d)[["run", "animal", "human", "k_animal", "k_human", "raw_spearman", "estimate", "ci_lo", "ci_hi", "metric", "n_genes"]])
S = pd.concat(rows); S.to_csv(os.path.join(O, "SENS_SUMMARY.csv"), index=False)
print("SENS_SUMMARY rows", len(S), "runs", S.run.nunique(), flush=True)

# 2. Hallmark sets in the core genes (exploratory). Universe = genes pooled in mouse, rat and human brain,
#    i.e. the genes that could have entered the core.
P = {s: pd.read_csv(os.path.join(O, "pooled", s + "__brain__all.tsv.gz"), sep="\t").set_index("gene") for s in ("Mus_musculus", "Rattus_norvegicus", "Homo_sapiens")}
U = set(P["Mus_musculus"].index) & set(P["Rattus_norvegicus"].index) & set(P["Homo_sapiens"].index)
G = pd.read_csv(os.path.join(O, "CORE_GENES_brain.csv"))
assert len(set(G.gene) - U) <= 0.01 * len(G), "core genes outside the universe: %d" % len(set(G.gene) - U)
gm = {l.split("\t")[0]: {x for x in l.rstrip("\n").split("\t")[2:] if x} for l in open(os.path.join(R, "meta", "MSigDB_Hallmark_2020.gmt"), encoding="utf-8")}
out = []
for d in ("up", "down"):
    core = set(G.gene[G.direction == d]) & U
    for name, gs in gm.items():
        gs = gs & U; k = len(core & gs)
        if len(gs) < 10: continue
        orr, p = stats.fisher_exact([[k, len(core) - k], [len(gs) - k, len(U) - len(core) - len(gs) + k]], alternative="greater")
        out.append(dict(core_direction=d, pathway=name, set_in_universe=len(gs), core_in_universe=len(core), overlap=k,
                        expected=len(core) * len(gs) / len(U), odds_ratio=orr, p=p))
E = pd.DataFrame(out); E["fdr"] = stats.false_discovery_control(E.p.to_numpy())   # Benjamini-Hochberg over all tests of both directions
E.sort_values(["core_direction", "p"]).to_csv(os.path.join(O, "CORE_PATHWAYS.csv"), index=False)
print("CORE_PATHWAYS tests", len(E), "| FDR<0.05:", int((E.fdr < 0.05).sum()), "| universe", len(U), flush=True)

# 3. per-dataset values of four example genes (rule, not a choice by eye: four-species, human-supported core genes
#    with the largest absolute mouse change, two up and two down)
hs = G[(G.tier == "four species") & (G.human_supported.astype(str) == "True")]
ex = [g for d in ("up", "down") for g in hs[hs.direction == d].assign(a=lambda t: t.mouse_log2fc.abs()).sort_values("a", ascending=False).head(2).gene]
UC = pd.read_csv(os.path.join(O, "USED_CONTRASTS.csv")); UC = UC[UC.stratum.str.endswith("|brain|all")]
L = pd.concat(ch[ch.gene_human.isin(ex)] for ch in pd.read_csv(os.path.join(R, "genemap", "LONG.tsv.gz"), sep="\t",
                                                                usecols=["contrast", "gene_human", "log2fc", "se"], chunksize=1000000))
gf = L.merge(UC[["stratum", "contrast", "accession", "n"]], on="contrast").rename(columns={"gene_human": "gene"})
gf["example_rank"] = gf.gene.map({g: i for i, g in enumerate(ex)})
gf.sort_values(["example_rank", "stratum", "contrast"]).to_csv(os.path.join(O, "GENE_FOREST.csv"), index=False)
print("GENE_FOREST genes", ex, "rows", len(gf), flush=True)
print("FIGDATA_DONE")
