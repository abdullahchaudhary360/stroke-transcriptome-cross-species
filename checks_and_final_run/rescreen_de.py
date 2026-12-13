"""Datasets added after the full second screening (Task H), 13 Dec 2026. Same DE functions as the paper (de_p1.py).  python rescreen_de.py <rerun dir> -> research-data/de_new/
Stroke side of GSE78200: left = ischaemic (paper PMID 29516010: fold changes given as left/right, 'compared with the contralateral brain', deficit of the RIGHT paw)."""
import os, sys, gzip, io, tarfile, numpy as np, pandas as pd
B = os.path.abspath(sys.argv[1]); ROOT = os.path.join(B, "research-data"); N = os.path.join(B, "newdata"); sys.path.insert(0, ROOT)
g = {"__name__": "de_lib", "__file__": os.path.join(ROOT, "de_p1.py")}; sys.argv = ["de_p1.py", ROOT]; exec(compile(open(g["__file__"], encoding="utf-8").read().split("\nif __name__")[0], "de_p1.py", "exec"), g)
OUT = os.path.join(ROOT, "de_new"); os.makedirs(os.path.join(OUT, "expr"), exist_ok=True); g["OUT"] = OUT; g["RSCRIPT"] = os.path.expanduser("~/.local/share/mamba/envs/p1r/bin/Rscript"); AN = os.path.join(ROOT, "annotation")
p = lambda a, f: os.path.join(N, a, f)
def tab(a, f, **k): return pd.read_csv(p(a, f), index_col=0, **k)
def matrix(a):
    L = [l.rstrip("\n").replace('"', "").split("\t") for l in gzip.open(p(a, a + "_series_matrix.txt.gz"), "rt").read().split("!series_matrix_table_begin\n")[1].split("!series_matrix_table_end")[0].splitlines()]
    X = pd.DataFrame(L[1:], columns=L[0]).set_index("ID_REF").apply(pd.to_numeric, errors="coerce"); assert not g["geo2r_log"](X.values), a; return X
def plat(f, skip): return pd.read_csv(os.path.join(N, "plat", f), sep="\t", skiprows=skip, dtype=str, quoting=3, on_bad_lines="skip")
def idmap(a, feat, sym):
    m = pd.DataFrame({"feature": list(feat), "symbol": list(sym)}).dropna(); m = m[(m.symbol != "") & ~m.feature.duplicated(keep=False)]; m.to_csv(os.path.join(AN, f"idmap_{a}.tsv"), sep="\t", index=False); return m.feature
def begin(f): return next(i for i, l in enumerate(open(os.path.join(N, "plat", f), errors="replace")) if l.startswith("!platform_table_begin")) + 1
def s78200(): X = tab("GSE78200", "GSE78200_fpkm.csv.gz"); return X[X.index.str.startswith("ENSRNOT")]
def s227317(): X = tab("GSE227317", "GSE227317_mRNA.FPKM.txt.gz", sep="\t"); return X[X.index.str.startswith("ENSRNOT")]
def s268634(): return tab("GSE268634", "GSE268634_transcript_sample_count.xls.gz", sep="\t")
def s345907(): X = tab("GSE345907", "GSE345907_GHRL22060523_mRNA_gene_counts_FPKM.tsv.gz", sep="\t"); X = X[[c for c in X if c.endswith("_count")]]; X.columns = [c[:-6] for c in X]; return X[X.index.str.startswith("ENSRNOG")]
def s232014(): X = tab("GSE232014", "GSE232014_gene_exp-hxm.txt.gz", sep="\t"); X = X[[c for c in X if c.endswith("_COUNT")]]; X.columns = [c[:-6] for c in X]; return X
def s202659(): X = tab("GSE202659", "GSE202659_genes_fpkm_expression.txt.gz", sep="\t", low_memory=False); X = X[[c for c in X if c.startswith("count.")]]; X.columns = [c[6:] for c in X]; return X[X.index.str.startswith("ENSMUSG")]
def s252622(): return tab("GSE252622", "GSE252622_rlog_norm_expr_matrix.csv.gz").set_index("ensembl_id").drop(columns="gene_symbol")
def s309181(): return pd.read_excel(p("GSE309181", "GSE309181_bulk_rnaseq_raw_counts.xlsx"), index_col=0)
def s312001(): return tab("GSE312001", "GSE312001_all_counts.csv.gz")
def s158312(): return tab("GSE158312", "GSE158312_mrna_salmon_counts.csv.gz")
def s98319():   # probe -> symbol from the submitter's mRNA table; only protein-coding probes
    z = pd.read_csv(p("GSE98319", "mRNA_probes.csv")).drop_duplicates("ProbeName"); X = matrix("GSE98319"); return X[X.index.isin(idmap("GSE98319", z.ProbeName, z.GeneSymbol))]   # csv = ProbeName and GeneSymbol from BOTH sheets (up, down) of the submitter's xls
def s160030():  # coding probes of GPL21035; the first ORF column holds the symbol
    f = "GPL21035.txt"; t = plat(f, begin(f)); t = t[t.GENE_TYPE == "Coding"]; X = matrix("GSE160030"); return X[X.index.isin(idmap("GSE160030", t.ID, t.ORF))]
def s120565(): t = plat("GPL22598.txt", begin("GPL22598.txt")); X = matrix("GSE120565"); return X[X.index.isin(idmap("GSE120565", t.ID, t.GeneSymbol))]
def s146882():  # probesets whose RefSeq mRNA (NM_) entries name exactly one gene
    t = plat("GPL23178.txt", begin("GPL23178.txt")); t = t[t.gene_assignment.fillna("").str.contains("NM_")]
    s = t.gene_assignment.map(lambda v: {q.split(" // ")[1].strip() for q in v.split(" /// ") if q.strip().startswith("NM_") and " // " in q}); X = matrix("GSE146882"); return X[X.index.isin(idmap("GSE146882", t.ID[s.map(len) == 1], s[s.map(len) == 1].map(lambda q: next(iter(q)))))]
def s236381():  # expression level = IP + supernatant (the platform's own definition), on the linear scale
    t = plat("GPL25759.txt", begin("GPL25759.txt")); t = t[t.TRANSCRIPT_TYPE.str.contains("protein|mRNA", na=False)]; X = pd.read_excel(p("GSE236381", "GSE236381_Matrix.xlsx"), index_col=0)
    Y = pd.DataFrame({c: np.log2(2 ** X[f"{c}(IP,Normalized)"].astype(float) + 2 ** X[f"{c}(Sup,Normalized)"].astype(float)) for c in ("C1", "C2", "C3", "T1", "T2", "T3")}); return Y[Y.index.isin(idmap("GSE236381", t.ID, t["GENE SYMBOL"]))]
def s201258():  # Arraystar m6A array, same definition as GSE236381: expression level = IP + supernatant
    t = plat("GPL25916.txt", begin("GPL25916.txt")); t = t[t.TRANSCRIPT_TYPE == "protein_coding"]; X = pd.read_csv(p("GSE201258", "GSE201258_normalized_data.txt.gz"), sep="\t", index_col=0)
    Y = pd.DataFrame({s: np.log2(2 ** X[f"{s}(IP,Normalized)"].astype(float) + 2 ** X[f"{s}(Sup,Normalized)"].astype(float)) for s in ("A1", "A2", "A3", "B1", "B2", "B3")}); return Y[Y.index.isin(idmap("GSE201258", t.ID, t.ORF))]
def s198710():  # platform table has sequences only; probe -> gene by exact match to Ensembl cDNA (map_gpl21827.py)
    t = pd.read_csv(os.path.join(N, "plat", "GPL21827_symbols.csv")); X = matrix("GSE198710"); return X[X.index.isin(idmap("GSE198710", t.ID, t.GENE_SYMBOL))]
def s146930():  # one 10x library = one pool of 4 mice = one sample (registered rule); all cells of a library summed
    from scipy.io import mmread; import glob; d = {}
    for f in sorted(glob.glob(p("GSE146930", "*_matrix.mtx.gz"))):
        n = os.path.basename(f).split("_SingleCell_")[1][:-14]; gn = pd.read_csv(f.replace("matrix.mtx", "genes.tsv"), sep="\t", header=None)[0]; d[n] = pd.Series(np.asarray(mmread(gzip.open(f)).tocsr().sum(1)).ravel(), index=gn)
    X = pd.DataFrame(d); return X[X.index.str.startswith("ENSMUSG")]
def s304010():
    import glob, h5py, scipy.sparse as sp; d = {}
    for f in sorted(glob.glob(p("GSE304010", "*.h5"))):
        with h5py.File(f) as h: m = h["matrix"]; M = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]); gn = [x.decode() for x in m["features/id"][:]]
        d[os.path.basename(f).split("_", 1)[1].split("_cortex")[0]] = pd.Series(np.asarray(M.sum(1)).ravel(), index=gn)
    X = pd.DataFrame(d); return X[X.index.str.startswith("ENSMUSG")]
w = lambda s: s.split(); MM, RR, HH = "Mus musculus", "Rattus norvegicus", "Homo sapiens"; AR, CT, NT = "limma (array, series matrix, quantile-normalised)", "DESeq2 (counts)", "limma (normalised table)"; ib = " + individual block"
D = {"GSE78200_p1": (s78200, RR, "brain", "acute", w("P45L P52L P61L P71L P72L"), w("P45R P52R P61R P71R P72R"), NT + ib, w("45 52 61 71 72") * 2),
 "GSE227317_p1": (s227317, RR, "brain", "acute", w("T01 T02 T03 T04 T05"), w("T06 T07 T08 T09 T10"), NT, None),
 "GSE268634_p1": (s268634, RR, "brain", "unknown", w("IR1 IR2 IR3"), w("S1 S2 S3"), CT, None),
 "GSE345907_p1": (s345907, RR, "brain", "subacute", w("MCAO-1 MCAO-2 MCAO-3"), w("Sham-1 Sham-2 Sham-3"), CT, None),
 "GSE232014_p1": (s232014, MM, "brain", "acute", w("I1h/R6h1 I1h/R6h2 I1h/R6h3"), w("Sham1 Sham2 Sham3"), CT, None),
 "GSE98319_p1": (s98319, MM, "brain", "acute", w("GSM2591653 GSM2591655 GSM2591656"), w("GSM2591648 GSM2591649 GSM2591651"), AR, None),
 "GSE202659_p1": (s202659, MM, "brain", "unknown", w("tMCAO_1 tMCAO_2 tMCAO_3"), w("Sham_1 Sham_2 Sham_3"), CT, None),
 "GSE252622_p1": (s252622, MM, "brain", "subacute", w("Stroke_Ctrl_r1 Stroke_Ctrl_r2 Stroke_Ctrl_r3"), w("Ctrl_r1 Ctrl_r2 Ctrl_r3"), NT, None),
 "GSE309181_p1": (s309181, MM, "brain", "acute", w("WT1IL WT2IL WT3IL"), w("WT1CL WT2CL WT3CL"), CT + ib, w("1 2 3") * 2),
 "GSE312001_p1": (s312001, MM, "brain", "subacute", w("NIOips1 NIOips2 NIOips3"), w("Shamips1 Shamips2 Shamips3"), CT, None),
 "GSE120565_p1": (s120565, MM, "brain", "acute", w("GSM3403217 GSM3403220 GSM3403226"), w("GSM3403219 GSM3403221 GSM3403227"), AR + ib, w("1 2 3") * 2),
 "GSE160030_p1": (s160030, MM, "brain", "acute", w("GSM4855062 GSM4855066 GSM4855069 GSM4855073"), w("GSM4855075 GSM4855078 GSM4855081 GSM4855084"), AR, None),
 "GSE146882_p1": (s146882, HH, "blood", "unknown", ["GSM%d" % i for i in range(4408702, 4408712)], ["GSM%d" % i for i in range(4408712, 4408722)], AR, None),
 "GSE236381_p1": (s236381, HH, "blood", "unknown", w("T1 T2 T3"), w("C1 C2 C3"), AR, None),
 "GSE158312_p1": (s158312, HH, "blood", "acute", None, None, CT, None),
 "GSE201258_p1": (s201258, RR, "brain", "subacute", w("B1 B2 B3"), w("A1 A2 A3"), AR, None),
 "GSE198710_p1": (s198710, HH, "blood", "unknown", ["GSM%d" % i for i in range(5955658, 5955663)], ["GSM%d" % i for i in range(5955653, 5955658)], AR, None),
 "GSE146930_p1": (s146930, MM, "brain", "subacute", w("Stroke_Rep1 Stroke_Rep2"), w("Control_Rep1 Control_Rep2"), CT, None),
 "GSE304010_p1": (s304010, MM, "brain", "subacute", w("MCAO_7d MCAO_14d"), w("MCAO_control_7d MCAO_control_14d"), CT, None)}
rows, gate = [], []
for cid, (load, sp, ti, ph, s, k, method, animal) in D.items():
    X = load()
    if s is None: k = [c for c in X if "Healthy_Control" in c]; s = [c for c in X if c not in k]; assert (len(s), len(k)) == (20, 4)
    X = X[s + k].apply(pd.to_numeric, errors="coerce").astype(float); counts = method.startswith("DESeq2"); q = method.startswith("limma (array"); X = X.dropna() if not counts else X.fillna(0); nid = X.shape[0]
    X, note = g["clean_ids"](X, counts)
    if counts: assert (X.values >= 0).all() and X.sum().median() > 3e6, cid; X = X.round()
    elif not q and X.values.max() > 100: X = np.log2(X.clip(lower=0) + 1)
    groups = pd.Series(["stroke"] * len(s) + ["control"] * len(k), index=s + k); block = pd.Series(animal, index=s + k) if animal else None
    X.to_csv(os.path.join(OUT, "expr", cid + ".tsv.gz"), sep="\t", index_label="feature"); g["qc_metrics"](cid, X, groups, counts, q)
    r = g["deseq"](X, groups, block) if counts else g["limma"](X, groups, block, quantile=q); r.to_csv(os.path.join(OUT, cid + ".tsv.gz"), sep="\t", index_label="gene")
    rows.append(dict(contrast=cid, accession=cid.split("_")[0], species=sp, tissue=ti, phase=ph, n_stroke=len(s), n_control=len(k), method=method, id_type="probe" if q else ("ensembl" if str(X.index[0]).startswith("ENS") else "symbol/other"), genes=len(r), sig_fdr05=int((r.fdr < .05).sum()), status="ok", note=("added after the second screening, 13 Dec 2026; " + note).strip("; ")))
    Z = np.log2(X / X.sum() * 1e6 + 1) if counts else X; Y = Z[(X > 0).all(axis=1)] if not q else Z; c = np.corrcoef(Y.values.T); med = float(np.median(c[np.triu_indices_from(c, 1)])); pc = pd.read_csv(os.path.join(OUT, "qc_metrics", cid + ".tsv"), sep="\t"); zz = [abs((pc[a] - pc[a].mean()) / pc[a].std()).max() for a in ("PC1", "PC2")]
    gate.append(dict(contrast=cid, genes_used=len(Y), median_pairwise_r=round(med, 3), min_r=round(float(c.min()), 3), gate3="pass" if med >= .5 else "FAIL", max_z_PC1=round(zz[0], 2), max_z_PC2=round(zz[1], 2), outlier=max(zz) > 3, libraries="; ".join("%.1fM" % (v / 1e6) for v in X.sum()) if counts else "")); print(cid, nid, rows[-1]["genes"], "sig", rows[-1]["sig_fdr05"], gate[-1], flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "DE_INDEX.csv"), index=False); pd.DataFrame(gate).to_csv(os.path.join(OUT, "GATE3_new.csv"), index=False); print("RESCREEN_DE_DONE", len(rows))
