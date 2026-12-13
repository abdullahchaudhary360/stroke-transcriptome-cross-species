"""The four comparisons that stay out of the main analysis (GSE23162 p1/p2 = all knock-out animals; GSE5902_p1 = two-colour arrays, dye confounded, failed quality;
GSE270766_p4 = failed Gate 3), analysed only for the 'what if every questioned comparison were kept' check."""
import os, sys, pickle, io, gzip, numpy as np, pandas as pd, subprocess
B = os.path.abspath(sys.argv[1]); ROOT = os.path.join(B, "research-data"); sys.path.insert(0, ROOT); sys.argv = ["de_p1.py", ROOT]
g = {"__name__": "de_lib", "__file__": os.path.join(ROOT, "de_p1.py")}; exec(compile(open(g["__file__"], encoding="utf-8").read(), "de_p1.py", "exec"), g)
OUT = os.path.join(ROOT, "de_notkept"); os.makedirs(OUT, exist_ok=True); g["OUT"] = OUT; g["RSCRIPT"] = os.path.expanduser("~/.local/share/mamba/envs/p1r/bin/Rscript")
rows = []
def add(cid, sp, ph, res, ns, nk, method, idt): res.to_csv(os.path.join(OUT, cid + ".tsv.gz"), sep="\t", index_label="gene"); rows.append(dict(contrast=cid, accession=cid.split("_")[0], species=sp, tissue="brain", phase=ph, n_stroke=ns, n_control=nk, method=method, id_type=idt, genes=len(res), sig_fdr05=int((res.fdr < .05).sum()), status="ok", note="")); print(rows[-1])
T, plat, cur, buf = {}, None, None, None
for l in gzip.open(os.path.join(B, "soft", "GSE23162.soft.gz"), "rt", encoding="latin-1"):
    if l.startswith("^SAMPLE"): cur = l.split("=")[1].strip()
    elif l.startswith(("!sample_table_begin", "!platform_table_begin")): buf = []
    elif l.startswith("!platform_table_end"): plat = pd.read_csv(io.StringIO("".join(buf)), sep="\t", dtype=str, quoting=3); buf = None
    elif l.startswith("!sample_table_end"): T[cur] = pd.read_csv(io.StringIO("".join(buf)), sep="\t", index_col=0).VALUE.astype(float); buf = None
    elif buf is not None: buf.append(l)
X = pd.DataFrame(T); sym = plat.set_index("ID").Symbol
for cid, k, s in (("GSE23162_p1", range(570225, 570229), range(570229, 570241)), ("GSE23162_p2", range(570241, 570245), range(570245, 570257))):
    s, k = [f"GSM{i}" for i in s], [f"GSM{i}" for i in k]; Y = X[s + k]; Y = np.log2(Y.where(Y > 0)) if g["geo2r_log"](Y.values) else Y
    res = g["limma"](Y, pd.Series(["stroke"] * len(s) + ["control"] * len(k), index=s + k), quantile=True); res.index = sym.reindex(res.index); res = res[res.index.notna()].sort_values("mean_expr", ascending=False); res = res[~res.index.duplicated()]
    add(cid, "Mus musculus", "acute", res, len(s), len(k), "limma (array, series matrix, quantile-normalised)", "symbol/other")
M, A = pickle.load(open(os.path.join(B, "restored", "5902.pkl"), "rb")); use = [a for a in A if M[a]["p"] == "GPL4357"]   # wild type, 1 h and 24 h, Cy5 = stroke on every array
V = pd.DataFrame({a: pd.to_numeric(A[a].VALUE, errors="coerce").where(pd.to_numeric(A[a].Flag, errors="coerce").fillna(0) >= 0) for a in use}); V = V - V.median()
p, buf = None, None
for l in gzip.open(os.path.join(B, "soft", "GSE5902.soft.gz"), "rt", encoding="latin-1"):
    if l.startswith("^PLATFORM"): on = "GPL4357" in l
    elif l.startswith("!platform_table_begin"): buf = [] if on else None
    elif l.startswith("!platform_table_end"):
        if buf: p = pd.read_csv(io.StringIO("".join(buf)), sep="\t", dtype=str, quoting=3)
        buf = None
    elif buf is not None: buf.append(l)
G = p.set_index("ID").GENE; V.index = G.reindex(V.index).values; V = V[V.index.notna()].groupby(level=0).mean().dropna(thresh=8); V.to_csv(os.path.join(OUT, "5902.tsv"), sep="\t")
subprocess.run([g["RSCRIPT"], "-e", f'library(limma); x<-as.matrix(read.delim("{OUT}/5902.tsv",row.names=1)); f<-eBayes(lmFit(x,rep(1,ncol(x)))); write.table(data.frame(gene=rownames(x),log2fc=f$coefficients[,1],se=sqrt(f$s2.post)*f$stdev.unscaled[,1],stat=f$t[,1],p=f$p.value[,1],fdr=p.adjust(f$p.value[,1],"BH"),mean_expr=1),"{OUT}/5902o.tsv",sep="\\t",quote=F,row.names=F)'], check=True)
add("GSE5902_p1", "Mus musculus", "acute", pd.read_csv(os.path.join(OUT, "5902o.tsv"), sep="\t", index_col=0), len(use), len(use), "limma (one-sample on two-colour log ratios)", "symbol/other")
add("GSE270766_p4", "Mus musculus", "chronic", pd.read_csv(os.path.join(ROOT, "de", "GSE270766_p4.tsv.gz.excluded"), sep="\t", index_col=0, compression="gzip"), 3, 5, "DESeq2 (counts)", "ensembl")
pd.DataFrame(rows).to_csv(os.path.join(OUT, "DE_INDEX.csv"), index=False)
