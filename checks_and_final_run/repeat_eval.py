"""Do the datasets released after the search follow the pooled profiles and the core genes?  repeat_eval.py <root> -> <root>/explore6/REPEAT_SEARCH_DATASETS.csv (descriptive; none of these datasets is in the pooled profiles)"""
import sys, numpy as np, pandas as pd; from scipy import stats
R = sys.argv[1]; L = pd.read_csv("research-data/genemap_repeat/LONG.tsv.gz", sep="\t"); P = {k: pd.read_csv(f"{R}/meta_out/pooled/{s}__brain__all.tsv.gz", sep="\t").set_index("gene").log2fc for k, s in (("mouse", "Mus_musculus"), ("rat", "Rattus_norvegicus"), ("human", "Homo_sapiens"))}
assert not set(L.contrast) & set(pd.read_csv(f"{R}/meta_out/USED_CONTRASTS.csv").contrast); C = pd.read_csv(f"{R}/meta_out/CORE_GENES_brain.csv").set_index("gene").direction.map({"up": 1, "down": -1}); out = []
for c, d in L.groupby("contrast"):
    x = d.set_index("gene_human").log2fc; x = x[x != 0]; sp = "rat" if "ratt" in d.columns or c == "GSE250420_p1" else "mouse"; i = x.index.intersection(C.index); a = x.index.intersection(P[sp].index); ok = np.sign(x[i]) == C[i]
    r = dict(contrast=c, species=sp, genes=len(x), core_measured=len(i), core_same=int(ok.sum()), core_pct=round(100 * ok.mean(), 1), up_pct=round(100 * ok[C[i] == 1].mean(), 1), down_pct=round(100 * ok[C[i] == -1].mean(), 1), all_pct=round(100 * (np.sign(x[a]) == np.sign(P[sp][a])).mean(), 1))
    for k in P: j = x.index.intersection(P[k].index); r["r_" + k] = round(stats.spearmanr(x[j], P[k][j])[0], 3)
    out.append(r)
o = pd.DataFrame(out); print(o.to_string()); o.to_csv(f"{R}/explore6/REPEAT_SEARCH_DATASETS.csv", index=False)
