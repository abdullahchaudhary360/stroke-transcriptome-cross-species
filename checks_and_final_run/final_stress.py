"""Is the change after restoring GSE56267 real? Alternatives for that one dataset, and which side moves the result."""
import sys, os, numpy as np, pandas as pd; from scipy import stats
B = os.path.abspath("."); ROOT = B + "/" + (sys.argv[1] if len(sys.argv) > 1 else "D_final"); sys.path.insert(0, ROOT); import p1_meta as M
sys.argv = ["de_p1.py", ROOT]; g = {"__name__": "x", "__file__": ROOT + "/de_p1.py"}; exec(compile(open(g["__file__"], encoding="utf-8").read(), "de", "exec"), g)
L = pd.read_csv(ROOT + "/genemap/LONG.tsv.gz", sep="\t").rename(columns={"gene_human": "gene"}); U = pd.read_csv(ROOT + "/meta_out/USED_CONTRASTS.csv")
NEW = {"GSE56267", "GSE106294", "GSE301448", "GSE199066", "GSE211253"}
def prof(st, drop=(), repl=None):
    u = U[(U.stratum == st + "|brain|all") & ~U.accession.isin(drop)]; d = L[L.contrast.isin(u.contrast)].copy(); d["dataset"] = d.contrast.map(dict(zip(u.contrast, u.accession)))
    if repl is not None: d = pd.concat([d[d.dataset != "GSE56267"], repl.assign(dataset="GSE56267")])
    return M.meta_by_gene(d[["dataset", "gene", "log2fc", "se"]])
X = pd.read_csv(ROOT + "/de/expr/GSE56267_p1.tsv.gz", sep="\t", index_col=0); sym = pd.read_csv(ROOT + "/annotation/idmap_GSE56267.tsv", sep="\t", dtype=str).set_index("feature").symbol; X.index = X.index.astype(str)
S = ["GSM1357999", "GSM1358000", "GSM1358001", "GSM1358002", "GSM1358003", "GSM1358005", "GSM1358006"]; K = ["GSM1357994", "GSM1357995", "GSM1357996", "GSM1357997", "GSM1357998", "GSM1358004"]; IDX = {"GSM1358004", "GSM1358005", "GSM1358006"}
def de(s, k, cov=None):
    r = g["deseq"](X, pd.Series(["stroke"] * len(s) + ["control"] * len(k), index=s + k), cov=cov); r = r[(r.mean_expr >= 10) & r.se.notna()]; r["gene"] = sym.reindex(r.index).values
    assert r.gene.notna().sum() > 10000, "gene mapping failed"
    return r[r.gene.notna()].sort_values("mean_expr", ascending=False).drop_duplicates("gene")[["gene", "log2fc", "se"]], int((r.fdr < .05).sum())
alt = {"batch as covariate": de(S, K, pd.Series({x: ("idx" if x in IDX else "main") for x in S + K})), "without the 3 index-batch samples (5 v 5)": de([x for x in S if x not in IDX], [x for x in K if x not in IDX]), "without GSM1357994 (low depth) ": de(S, K[1:])}
m1, r1 = prof("Mus_musculus"), prof("Rattus_norvegicus"); m0, r0 = prof("Mus_musculus", NEW), prof("Rattus_norvegicus", NEW); h0, h1 = prof("Homo_sapiens", NEW), prof("Homo_sapiens"); sg = lambda x: np.sign(x.log2fc); out = []
def row(n, m, r, h):
    a = m.index.intersection(h.index); b = r.index.intersection(h.index); c = m.index.intersection(r.index); rob = c[((m.fdr[c] < .05) & (r.fdr[c] < .05) & (sg(m)[c] == sg(r)[c])).values]; i = rob.intersection(h.index); s = sg(h)[i] == sg(m)[i]
    out.append(dict(run=n, r_mouse=stats.spearmanr(m.log2fc[a], h.log2fc[a])[0], r_rat=stats.spearmanr(r.log2fc[b], h.log2fc[b])[0], robust=len(rob), in_human=len(i), same=int(s.sum()), pct=s.mean() * 100, all_gene_pct=(sg(m)[a] == sg(h)[a]).mean() * 100)); print(out[-1], flush=True)
row("all datasets", m1, r1, h1); row("without GSE56267", m1, r1, prof("Homo_sapiens", ["GSE56267"]))
row("without GSE136405 (shared shams)", prof("Mus_musculus", ["GSE136405"]), r1, h1); row("without GSE112348 (shared shams)", prof("Mus_musculus", ["GSE112348"]), r1, h1)
L0, U0 = L, U; NK = pd.read_csv(B + "/research-data/genemap_notkept/LONG.tsv.gz", sep="\t").rename(columns={"gene_human": "gene"}); print("not kept:", NK.groupby("contrast").size().to_dict())
IX = pd.read_csv(B + "/research-data/de_notkept/DE_INDEX.csv"); IX["stratum"] = IX.species.str.replace(" ", "_") + "|" + IX.tissue + "|all"; print(IX[["contrast", "stratum"]].values.tolist())
L = pd.concat([L0, NK]); U = pd.concat([U0, IX[["stratum", "accession", "contrast"]]]).drop_duplicates(["stratum", "accession"]) ; row("plus the comparisons not kept", prof("Mus_musculus"), prof("Rattus_norvegicus"), h1); L, U = L0, U0
for n, (d, ns) in alt.items(): print(n, "sig genes", ns); row("after; GSE56267 " + n, m1, r1, prof("Homo_sapiens", repl=d))
for a in U[U.stratum == "Homo_sapiens|brain|all"].accession: row("after, leaving out " + a, m1, r1, prof("Homo_sapiens", [a]))
for a, c in U[U.stratum == "Homo_sapiens|brain|all"][["accession", "contrast"]].values:
    d = L[L.contrast == c].set_index("gene").log2fc; j = d.index.intersection(m1.index); print(a, c, "alone vs mouse r =", round(stats.spearmanr(d[j], m1.log2fc[j])[0], 3), len(j))
H = L[L.contrast.isin(U[U.stratum == "Homo_sapiens|brain|all"].contrast)].pivot(index="gene", columns="contrast", values="log2fc"); print(H.corr(method="spearman").round(3).to_string())
pd.DataFrame(out).round(4).to_csv("D_FINAL_STRESS.csv", index=False)
