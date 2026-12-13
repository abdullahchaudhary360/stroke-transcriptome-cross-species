"""Paper 1 corrections (13 Dec 2026) found by the Task A/B adjudication and the label check. Same DE functions as the paper (de_p1.py).
   python corrections_de.py <rerun dir>  -> research-data/de_corr/
 GSE294912_p1  paired design (pairs A2, A4, B1 are in the sample titles; the approved decision of 16 Nov already said paired)
 GSE112348_p1  loader error: genes that Cufflinks had renamed CUFF.n in some files were read as zero there; now identified by transcript id
 GSE178439_p1  wrongly filed as non-coding only: 33,255 protein-coding probes (circRNA and lncRNA probes are not used)
 GSE223714_p1  wrongly excluded: ischaemic v contralateral cortex, day 1 (4 v 4; animals only partly paired -> unpaired, as de_p1.pairs() requires complete pairs)
 GSE266033_p1  wrongly excluded as 2 v 1: 'Sham' is the contralateral hemisphere of the same WT animals (3 pairs; file names RH/LH agree with the labels in all three)"""
import os, sys, glob, gzip, re, numpy as np, pandas as pd
B = os.path.abspath(sys.argv[1]); ROOT = os.path.join(B, "research-data"); NEW = os.path.join(B, "restored", "new"); sys.path.insert(0, ROOT)
def lib(f, name):
    g = {"__name__": name, "__file__": os.path.join(ROOT, f)}; sys.argv = [f, ROOT]; exec(compile(open(g["__file__"], encoding="utf-8").read().split("\nif __name__")[0], f, "exec"), g); return g
g = lib("de_p1.py", "de_lib"); OUT = os.path.join(ROOT, "de_corr"); os.makedirs(os.path.join(OUT, "expr"), exist_ok=True); g["OUT"] = OUT; g["RSCRIPT"] = os.path.expanduser("~/.local/share/mamba/envs/p1r/bin/Rscript")
from scipy.io import mmread
def s294912(): return pd.read_csv(os.path.join(ROOT, "de", "expr", "GSE294912_p1.tsv.gz"), sep="\t", index_col=0)
def s112348():  # Cufflinks gives a locus a file-specific gene id (CUFF.n) when it merges a novel isoform; known transcripts (ENSMUST) keep their id -> gene via transcript id
    X = pd.read_pickle(os.path.join(B, "restored", "GSE112348", "fpkm_by_transcript.pkl")); X = X[X.notna().all(axis=1)]; assert X.loc["ENSMUSG00000020932"].min() > 10   # Gfap is measured in every file
    return np.log2(X / X.sum() * 1e6 + 1)
def s178439():  # protein-coding probes only (circRNA and lncRNA probes dropped); annotation/idmap_GSE178439.tsv = probe -> RefSeq mRNA (platform table) -> symbol (org.Rn.eg.db)
    P = pd.read_csv(os.path.join(NEW, "GSE178439_pc.tsv"), sep="\t", header=None)[0]; L = gzip.open(os.path.join(NEW, "GSE178439_series_matrix.txt.gz"), "rt", errors="replace").read().split("!series_matrix_table_begin\n")[1].split("!series_matrix_table_end")[0]; L = [l.replace('"', "").split("\t") for l in L.splitlines() if l]
    X = pd.DataFrame(L[1:], columns=L[0]).set_index("ID_REF").astype(float); X = X[X.index.isin(P)]; print("protein-coding probes", len(X)); return X
def s223714(): return pd.DataFrame({os.path.basename(f).split("_")[0]: pd.read_csv(f, sep="\t", index_col=0).iloc[:, 0] for f in glob.glob(os.path.join(NEW, "GSE223714", "*.tsv.gz"))})
def s266033():
    o = {}
    for m in sorted(glob.glob(os.path.join(NEW, "GSE266033", "GSM82396[78]*matrix.mtx.gz")))[:6]:
        M = mmread(gzip.open(m)).tocsc(); G = pd.read_csv(m.replace("matrix.mtx", "features.tsv"), sep="\t", header=None)[1]; assert M.shape[0] == len(G)
        o[os.path.basename(m).split("_")[0]] = pd.Series(np.asarray(M.sum(1)).ravel(), index=G).groupby(level=0).sum(); print(os.path.basename(m)[:34], "cells", M.shape[1], "counts", int(M.sum()))
    return pd.DataFrame(o)
D = {  # contrast: loader, species, phase, stroke, control, method, animal of each sample
 "GSE294912_p1": (s294912, "Mus musculus", "acute", "GSM8929203 GSM8929207 GSM8929209", "GSM8929204 GSM8929208 GSM8929210", "DESeq2 (counts) + individual block", "A2 A4 B1 A2 A4 B1"),
 "GSE112348_p1": (s112348, "Mus musculus", "acute", " ".join("GSM30682%02d" % i for i in range(2, 11)), "GSM3068199 GSM3068200 GSM3068201", "limma (normalised table)", None),
 "GSE178439_p1": (s178439, "Rattus norvegicus", "subacute", "GSM5391169 GSM5391170 GSM5391171 GSM5391172", "GSM5391165 GSM5391166 GSM5391167 GSM5391168", "limma (array, series matrix, quantile-normalised)", None),
 "GSE223714_p1": (s223714, "Mus musculus", "acute", "GSM6975357 GSM6975359 GSM6975361 GSM6975362", "GSM6975356 GSM6975358 GSM6975360 GSM6975363", "DESeq2 (counts)", None),
 "GSE266033_p1": (s266033, "Mus musculus", "subacute", "GSM8239679 GSM8239681 GSM8239683", "GSM8239678 GSM8239680 GSM8239682", "DESeq2 (pseudobulk all cells) + individual block", "254 288 282 254 288 282")}
rows, gate = [], []
for cid, (load, sp, ph, s, k, method, animal) in D.items():
    s, k = s.split(), k.split(); X = load()[s + k].astype(float); counts = method.startswith("DESeq2"); X, note = g["clean_ids"](X, counts); groups = pd.Series(["stroke"] * len(s) + ["control"] * len(k), index=s + k)
    if counts: assert np.allclose(X, X.round(), atol=.5); X = X.round()
    block = pd.Series(animal.split(), index=s + k) if animal else None; q = method.startswith("limma (array")
    X.to_csv(os.path.join(OUT, "expr", cid + ".tsv.gz"), sep="\t", index_label="feature"); g["qc_metrics"](cid, X, groups, counts, q)
    r = g["deseq"](X, groups, block) if counts else g["limma"](X, groups, block, quantile=q); r.to_csv(os.path.join(OUT, cid + ".tsv.gz"), sep="\t", index_label="gene")
    rows.append(dict(contrast=cid, accession=cid.split("_")[0], species=sp, tissue="brain", phase=ph, n_stroke=len(s), n_control=len(k), method=method, id_type="symbol/other", genes=len(r), sig_fdr05=int((r.fdr < .05).sum()), status="ok", note="correction 13 Dec 2026; " + note))
    Z = np.log2(X / X.sum() * 1e6 + 1) if counts else X; Y = Z[(X > 0).all(axis=1)]; c = np.corrcoef(Y.values.T); med = float(np.median(c[np.triu_indices_from(c, 1)]))
    gate.append(dict(contrast=cid, genes_all_detected=len(Y), median_pairwise_r=round(med, 3), gate3="pass" if med >= .5 else "FAIL", libraries="; ".join("%.1fM" % (x / 1e6) for x in X.sum()) if counts else "")); print(rows[-1], gate[-1], "\n", flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "DE_INDEX.csv"), index=False); pd.DataFrame(gate).to_csv(os.path.join(OUT, "GATE3_corr.csv"), index=False)
