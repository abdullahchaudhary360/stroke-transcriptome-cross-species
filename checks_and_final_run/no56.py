"""Main results with human dataset GSE56267 left out (the dataset that carries part of the agreement).  no56.py <root> [<accession>] -> <root>/NO56.json (or prints for another accession)"""
import sys, os, json, numpy as np, pandas as pd; from scipy import stats
R = os.path.abspath(sys.argv[1]); drop = sys.argv[2] if len(sys.argv) > 2 else "GSE56267"; sys.path.insert(0, R); import p1_meta as M
src = open(R + "/explore6_b_p1.py").read(); ns = {"np": np, "pd": pd, "stats": stats}; exec(src[src.index("def ulm("):src.index("z = lambda t")], ns); ulm = ns["ulm"]
CT = pd.read_csv(R + "/explore6/resources/collectri_human.csv"); s = CT.source.astype(str); c = s.str.contains("_"); CT["source"] = np.where(c & s.str.contains("NFKB|REL"), "NFKB", np.where(c & s.str.contains("JUN|FOS"), "AP1", s)); CT = CT[~CT.source.str.contains("_")].drop_duplicates(["source", "target"])
L = pd.read_csv(R + "/genemap/LONG.tsv.gz", sep="\t").rename(columns={"gene_human": "gene"}); U = pd.read_csv(R + "/meta_out/USED_CONTRASTS.csv"); prof = lambda k: pd.read_csv(f"{R}/meta_out/pooled/{k}__brain__all.tsv.gz", sep="\t").set_index("gene")
def pool(st, dr=()):
    u = U[(U.stratum == st) & ~U.accession.isin(dr)]; d = L[L.contrast.isin(u.contrast)].copy(); d["dataset"] = d.contrast.map(dict(zip(u.contrast, u.accession))); return M.meta_by_gene(d[["dataset", "gene", "log2fc", "se"]])
m, r, hf = prof("Mus_musculus"), prof("Rattus_norvegicus"), prof("Homo_sapiens"); chk = pool("Homo_sapiens|brain|all"); j = chk.index.intersection(hf.index); assert len(j) == len(hf) and np.allclose(chk.log2fc[j], hf.log2fc[j]), "pooling differs from the main run"
def res(h):
    o = {}; sg = np.sign
    for k, x in (("m", m), ("r", r)): i = x.index.intersection(h.index); o[k] = f"{stats.spearmanr(x.log2fc[i], h.log2fc[i])[0]:.2f}"; o["same_" + k] = f"{100 * (sg(x.log2fc[i]) == sg(h.log2fc[i])).mean():.0f}"
    c = m.index.intersection(r.index); rob = c[(m.fdr[c] < .05) & (r.fdr[c] < .05) & (sg(m.log2fc[c]) == sg(r.log2fc[c]))].intersection(h.index); o.update(rob_h=f"{len(rob):,}", prop=f"{100 * (sg(h.log2fc[rob]) == sg(m.log2fc[rob])).mean():.1f}")
    T = {k: ulm(x.log2fc / x.se, CT) for k, x in (("m", m), ("r", r), ("h", h))}; i = T["m"].index.intersection(T["r"].index); i = i[(T["m"].fdr[i] < .05) & (T["r"].fdr[i] < .05) & (sg(T["m"].t[i]) == sg(T["r"].t[i]))]; o["tf_n"] = str(len(i)); o["tf"] = f"{100 * (sg(T['h'].t.reindex(i)) == sg(T['m'].t[i])).mean():.0f}"
    G = pd.read_csv(R + "/meta_out/H4_TARGET_GENES.csv"); rng = np.random.default_rng(20261213)
    for k, x in (("m", m), ("r", r)):
        i = x.index.intersection(h.index); t = [g for g in G[(G.outcome_class == "failed") & (G.database_supported.astype(str) == "True")].gene if g in i] if "database_supported" in G else []
        if t: a, b = stats.rankdata(x.log2fc[i]), stats.rankdata(h.log2fc[i]); p = i.get_indexer(t); ob = stats.spearmanr(x.log2fc[t], h.log2fc[t])[0]; nu = [stats.spearmanr(a[q], b[q])[0] for q in (rng.choice(len(i), len(t), replace=False) for _ in range(2000))]; o["h4_" + k] = f"{ob:.2f}"; o["h4n_" + k] = f"{np.mean(nu):.2f}"; o["h4p_" + k] = f"{(np.sum(np.array(nu) <= ob) + 1) / 2001:.2f}"; o["h4k_" + k] = str(len(t))
    return o
print("all human datasets ", res(hf)); n = res(pool("Homo_sapiens|brain|all", [drop])); print("without", drop, n)
if drop == "GSE56267": json.dump(n, open(R + "/NO56.json", "w"), indent=1)
