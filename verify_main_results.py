"""Pools the gene-level data of every brain dataset again and compares the main results with the published tables.   python verify_main_results.py"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy import stats
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f"{H}/pipeline"); import p1_meta as M
U = pd.read_csv(f"{H}/results/meta_out/USED_CONTRASTS.csv"); L = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(f"{H}/results/genemap/LONG_*.tsv.gz")]).rename(columns={"gene_human": "gene"}); bad = 0
def check(name, got, want, tol=0):
    global bad; ok = abs(got - want) <= tol; bad += not ok; print("OK  " if ok else "DIFF", name, "| recalculated", round(got, 4), "| published", round(want, 4), flush=True)
prof = {}
for sp in ("Homo_sapiens", "Rattus_norvegicus", "Mus_musculus"):
    u = U[U.stratum == f"{sp}|brain|all"]; d = L[L.contrast.isin(u.contrast)].copy(); d["dataset"] = d.contrast.map(dict(zip(u.contrast, u.accession)))
    r = M.meta_by_gene(d[["dataset", "gene", "log2fc", "se"]]); r = r.set_index("gene") if "gene" in r else r; p = pd.read_csv(f"{H}/results/meta_out/pooled/{sp}__brain__all.tsv.gz", sep="\t").set_index("gene"); prof[sp] = r
    i = r.index.intersection(p.index); check(f"{sp}: datasets", u.accession.nunique(), d.dataset.nunique()); check(f"{sp}: genes", len(i), len(p)); check(f"{sp}: largest difference of a pooled log2 fold change", float((r.log2fc[i] - p.log2fc[i]).abs().max()), 0, 1e-3)
h, r, m = prof.values(); C = pd.read_csv(f"{H}/results/meta_out/CONCORDANCE.csv"); C = C[C.human == "Homo_sapiens|brain|all"].set_index("animal").raw_spearman; s = np.sign
for n, x in (("Mus_musculus", m), ("Rattus_norvegicus", r)): i = x.index.intersection(h.index); check(f"{n} vs human brain, Spearman r", stats.spearmanr(x.log2fc[i], h.log2fc[i])[0], C[f"{n}|brain|all"], 5e-4)
i = m.index.intersection(r.index); rob = i[(m.fdr[i] < .05) & (r.fdr[i] < .05) & (s(m.log2fc[i]) == s(r.log2fc[i]))]; j = rob.intersection(h.index); core = int((s(m.log2fc[j]) == s(h.log2fc[j])).sum()); S = pd.read_csv(f"{H}/results/meta_out/CORE_SUMMARY.csv").set_index("tissue").loc["brain"]
check("robust rodent genes measured in human", len(j), int(S.of_those_measured_in_human), 5); check("core genes", core, int(S.core), 5); check("same direction in human (%)", 100 * core / len(j), 100 * S.prop_same_sign_in_human, 0.1)
print("ALL CHECKS PASSED" if not bad else f"{bad} CHECKS DIFFER"); sys.exit(bool(bad))
