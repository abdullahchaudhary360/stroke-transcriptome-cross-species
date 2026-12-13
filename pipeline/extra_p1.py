"""Paper 1 - exploratory checks that reviewers of mouse-versus-human expression studies ask for (NOT in the registration; labelled so).
   python extra_p1.py <root>   ->  meta_out/GENE_RULE_SENSITIVITY.csv, PUBLISHED_GENES_CHECK.csv
1. Agreement under different gene-selection rules (the dispute of PMID 23401516 versus PMID 25092317): all genes (the registered
   measure), genes significant in the animal, in human, in both; and with or without cell-type marker genes (composition check).
2. Whether shared stroke genes named in earlier papers are in the core set of this study."""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
R = sys.argv[1]; O = os.path.join(R, "meta_out")
P = lambda k: pd.read_csv(os.path.join(O, "pooled", k + ".tsv.gz"), sep="\t").set_index("gene")
hum = P("Homo_sapiens__brain__all"); AN = {"Mus_musculus": P("Mus_musculus__brain__all"), "Rattus_norvegicus": P("Rattus_norvegicus__brain__all")}
mk = pd.read_csv(os.path.join(R, "meta", "MARKERS_McKenzie2018_BRETIGEA103_all.tsv"), sep="\t")
gcol = [c for c in mk.columns if c.lower().startswith(("marker", "gene", "symbol"))][0]; markers = set(mk[gcol].astype(str).str.upper())
rows = []
for sp, a in AN.items():
    g = a.index.intersection(hum.index); x, y = a.loc[g], hum.loc[g]; ok = np.isfinite(x.log2fc) & np.isfinite(y.log2fc); x, y = x[ok], y[ok]
    RULES = {"all genes measured in both (registered measure)": np.ones(len(x), bool),
             "significant in the animal (FDR < 0.05)": (x.fdr < 0.05).to_numpy(),
             "significant in human (p < 0.05, uncorrected)": (y.p < 0.05).to_numpy(),
             "significant in human (FDR < 0.05)": (y.fdr < 0.05).to_numpy(),
             "significant in both (animal FDR < 0.05, human p < 0.05)": ((x.fdr < 0.05) & (y.p < 0.05)).to_numpy(),
             "cell-type marker genes removed": ~x.index.str.upper().isin(markers),
             "cell-type marker genes only": x.index.str.upper().isin(markers)}
    for nm, m in RULES.items():
        n = int(m.sum())
        rows.append(dict(animal=sp, rule=nm, n_genes=n, spearman=stats.spearmanr(x.log2fc[m], y.log2fc[m])[0] if n >= 10 else np.nan,
                         pearson=stats.pearsonr(x.log2fc[m], y.log2fc[m])[0] if n >= 10 else np.nan,
                         pct_same_direction=float(np.mean(np.sign(x.log2fc[m]) == np.sign(y.log2fc[m])) * 100) if n else np.nan))
S = pd.DataFrame(rows); S.to_csv(os.path.join(O, "GENE_RULE_SENSITIVITY.csv"), index=False)
print(S.round(3).to_string(index=False), flush=True)

PUB = [("TIMP1", "27213359"), ("LCN2", "27213359"), ("ATF3", "42643640"), ("MAFF", "42643640"), ("CEBPA", "42643640"), ("MYC", "42643640"), ("RELB", "42643640"),
       ("HSPA1A", "37337154"), ("CXCL1", "37337154"), ("CCL3", "37337154"), ("FOS", "37337154"), ("CXCL5", "40251566"), ("CD44", "40251566"), ("GAP43", "40251566"), ("MMP2", "40251566")]
G = pd.read_csv(os.path.join(O, "CORE_GENES_brain.csv")).set_index("gene")
out = []
for g, pm in PUB:
    d = dict(gene=g, named_in_pmid=pm, in_core=g in G.index, tier=G.tier.get(g, ""), direction=G.direction.get(g, ""))
    for k, t in (("mouse", AN["Mus_musculus"]), ("rat", AN["Rattus_norvegicus"]), ("human", hum)):
        d[k + "_log2fc"] = t.log2fc.get(g, np.nan); d[k + ("_fdr" if k != "human" else "_p")] = (t.fdr if k != "human" else t.p).get(g, np.nan)
    out.append(d)
Q = pd.DataFrame(out); Q.to_csv(os.path.join(O, "PUBLISHED_GENES_CHECK.csv"), index=False)
print(Q.round(3).to_string(index=False)); print("EXTRA_DONE in core:", int(Q.in_core.sum()), "of", len(Q))
