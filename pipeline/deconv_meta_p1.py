"""Paper 1 - cell-type layer, part 2 (OSF Amendment 2): pool the per-dataset Hedges g of each cell-type proportion estimate per species and phase
(registered random-effects method, one comparison per dataset, sorted-cell datasets excluded), and test whether the cross-species core genes are
cell-type markers.   python deconv_meta_p1.py research-data | --selftest
Writes meta_out/DECONV_META.csv, DECONV_DATASETS_USED.csv, CORE_MARKER_ENRICHMENT.csv"""
import os, sys, glob, re
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import p1_meta as M
MIXED = re.compile(r"mixed|whole|bulk|tissue|all cells|^n/?a$|^none$|^$", re.I)
def sorted_population(root, acc):
    f = os.path.join(root, "meta", "sample_sheets", acc + ".tsv")
    if not os.path.exists(f): return False
    t = pd.read_csv(f, sep="\t", dtype=str)
    return "cell_type" in t.columns and any(not MIXED.search(str(x).strip()) for x in t.cell_type.dropna().unique())
def enrich(core, universe, markers):
    """one-sided Fisher exact test: are the core genes over-represented among a cell type's markers? (within the universe)"""
    u = set(universe); c = set(core) & u; m = set(markers) & u
    a = len(c & m); b = len(c - m); cc = len(m - c); d = len(u) - a - b - cc
    odds, p = stats.fisher_exact([[a, b], [cc, d]], alternative="greater"); return dict(core_in_universe=len(c), markers_in_universe=len(m), overlap=a, expected=len(c) * len(m) / len(u), odds_ratio=odds, p=p)
def selftest():
    u = ["g%d" % i for i in range(1000)]; r = enrich(u[:100], u, u[:50] + u[900:950]); assert r["overlap"] == 50 and r["p"] < 1e-20 and abs(r["expected"] - 10) < 1e-9, r
    r0 = enrich(u[:100], u, u[500:600]); assert r0["overlap"] == 0 and r0["p"] == 1.0, r0
    assert MIXED.search("mixed brain cells") and not MIXED.search("microglia"); print("SELF-TEST PASSED")
def main(root):
    O = os.path.join(root, "meta_out"); E = pd.read_csv(os.path.join(O, "DECONV_SPV_EFFECTS.csv")); E = E[E.g.notna() & E.var_g.notna() & (E.var_g > 0)].copy()
    E["species"] = E.species.replace({"Rattus": "Rattus norvegicus"}); E["n"] = E.n_stroke + E.n_control
    srt = {a: sorted_population(root, a) for a in E.accession.unique()}; E["sorted_population"] = E.accession.map(srt)
    E.drop_duplicates("contrast")[["contrast", "accession", "species", "phase", "n", "sorted_population"]].to_csv(os.path.join(O, "DECONV_DATASETS_USED.csv"), index=False)
    E = E[~E.sorted_population]; rows = []
    for sp, g in E.groupby("species"):
        for ph in ("acute", "subacute", "chronic", "all"):
            sub = g if ph == "all" else g[g.phase == ph]
            if sub.empty: continue
            pick = sub.drop_duplicates("contrast").sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates("accession").contrast   # one comparison per dataset
            d = sub[sub.contrast.isin(pick)].rename(columns={"accession": "dataset", "cell_type": "gene", "g": "log2fc"}); d["se"] = np.sqrt(d.var_g); k = d.dataset.nunique()
            if k >= 2:
                m = M.meta_by_gene(d[["dataset", "gene", "log2fc", "se"]])
                for ct, r in m.iterrows(): rows.append(dict(species=sp, phase=ph, cell_type=ct, datasets=int(r.k), pooled_g=r.log2fc, ci_lo=r.ci_lo, ci_hi=r.ci_hi, p=r.p, I2=r.I2, tau2=r.tau2))
            else:
                for _, r in d.iterrows(): rows.append(dict(species=sp, phase=ph, cell_type=r.gene, datasets=1, pooled_g=r.log2fc, ci_lo=np.nan, ci_hi=np.nan, p=np.nan, I2=np.nan, tau2=np.nan))
    T = pd.DataFrame(rows); T.to_csv(os.path.join(O, "DECONV_META.csv"), index=False)
    print(T[T.phase == "all"].pivot(index="cell_type", columns="species", values="pooled_g").round(2).to_string(), flush=True)
    mk = pd.read_csv(os.path.join(root, "meta", "MARKERS_McKenzie2018_BRETIGEA103_all.tsv"), sep="\t"); P = lambda k: pd.read_csv(os.path.join(O, "pooled", k + ".tsv.gz"), sep="\t", index_col=0)
    uni = set(P("Mus_musculus__brain__all").index) & set(P("Rattus_norvegicus__brain__all").index) & set(P("Homo_sapiens__brain__all").index)
    core = pd.read_csv(os.path.join(O, "CORE_GENES_brain.csv")); res = []
    for direction in ("up", "down"):
        for ct, g in mk.groupby("cell_class"): res.append(dict(core_direction=direction, cell_type=ct, **enrich(core[core.direction == direction].gene, uni, g.gene)))
    Rr = pd.DataFrame(res); Rr["fdr"] = M.bh(Rr.p.to_numpy()); Rr.to_csv(os.path.join(O, "CORE_MARKER_ENRICHMENT.csv"), index=False)
    print(Rr[["core_direction", "cell_type", "overlap", "expected", "odds_ratio", "fdr"]].round(3).to_string(index=False)); print("DECONV_META_DONE")
if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main(sys.argv[1])
