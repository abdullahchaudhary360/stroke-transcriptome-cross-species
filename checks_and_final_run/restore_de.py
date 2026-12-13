"""Paper 1 rerun (13 Dec 2026): differential expression of comparisons that an independent second reader said were wrongly removed.
Uses the original functions of de_p1.py (same id cleaning, count/table rules, DESeq2, limma); only the file reading is new.
   python restore_de.py <rerun dir>   -> research-data/de_restored/  (DE_INDEX.csv, <contrast>.tsv.gz, expr/, qc_metrics/) + GATE3_restored.csv"""
import os, sys, pickle, csv, re
import numpy as np, pandas as pd
B = os.path.abspath(sys.argv[1]); ROOT = os.path.join(B, "research-data"); RES = os.path.join(B, "restored"); sys.path.insert(0, ROOT)
sys.argv = ["de_p1.py", ROOT]; g = {"__name__": "de_lib", "__file__": os.path.join(ROOT, "de_p1.py")}
exec(compile(open(g["__file__"], encoding="utf-8").read(), "de_p1.py", "exec"), g)
OUT = os.path.join(ROOT, "de_restored"); os.makedirs(os.path.join(OUT, "expr"), exist_ok=True); g["OUT"] = OUT
g["RSCRIPT"] = os.path.expanduser("~/.local/share/mamba/envs/p1r/bin/Rscript")
f = lambda n: os.path.join(RES, n)
def s56267():
    X = pd.read_csv(f("GSE56267_raw_counts_GRCh38.p13_NCBI.tsv.gz"), sep="\t", index_col=0); X.index = X.index.astype(str); return X
def s106294():
    X = pd.read_csv(f("GSE106294_Complete_geneList.csv.gz"), index_col=0); h = next(csv.reader(__import__("gzip").open(f("GSE106294_Complete_geneList.csv.gz"), "rt")))
    assert h[54:57] == ["WT.1_S2", "WT.2_S4", "WT.3_S6"] and h[60:63] == ["X4.PT_S7.1", "X5.PT_S9.1", "X6.PT_S11.1"]
    X = X.iloc[:, [53, 54, 55, 59, 60, 61]]; X.columns = ["GSM2835503", "GSM2835504", "GSM2835505", "GSM2835506", "GSM2835507", "GSM2835508"]; return X[X.index.notna()]
def s199066():
    X = pd.read_csv(f("GSE199066_All.counts.exp.txt.gz"), sep="\t", index_col=0)   # LS4 = GSM5963668: SRA fastq name R19021746-NBC190508-B-LS4 (checked 16 Nov)
    return X.rename(columns=dict(LS1="GSM5963666", LS2="GSM5963667", LS4="GSM5963668", LN1="GSM5963669", LN2="GSM5963670", LN3="GSM5963671"))
def s211253(): return pd.read_csv(f("GSE211253_Matrix.txt.gz"), sep="\t", index_col=0)
def s301448():
    X = pd.read_csv(f("GSE301448_Normalized_count.txt.gz"), sep="\t", dtype={"NAME ID TYPE": str}); n = X["NAME ID TYPE"].astype(str); date = n.str.match(r"^\d{1,2}-[A-Z][a-z]{2}$")
    c = [x for x in X.columns if "Sham mice (Ipsilateral" in x] + [x for x in X.columns if "MCAO mice (Ipsilateral" in x]; assert len(c) == 6, c
    X = X.loc[~date & n.ne("nan"), c]; X.index = n[X.index]; print("GSE301448: names turned into dates by Excel, dropped:", int(date.sum()))
    X.columns = ["GSM9083364", "GSM9083365", "GSM9083366", "GSM9083370", "GSM9083371", "GSM9083372"]; return X
D = {  # contrast: (loader, species, phase, stroke, control)
 "GSE56267_p1": (s56267, "Homo sapiens", "unknown", "GSM1357999 GSM1358000 GSM1358001 GSM1358002 GSM1358003 GSM1358005 GSM1358006", "GSM1357994 GSM1357995 GSM1357996 GSM1357997 GSM1357998 GSM1358004"),
 "GSE106294_p1": (s106294, "Mus musculus", "unknown", "GSM2835506 GSM2835507 GSM2835508", "GSM2835503 GSM2835504 GSM2835505"),
 "GSE301448_p1": (s301448, "Mus musculus", "subacute", "GSM9083370 GSM9083371 GSM9083372", "GSM9083364 GSM9083365 GSM9083366"),
 "GSE199066_p1": (s199066, "Rattus norvegicus", "unknown", "GSM5963666 GSM5963667 GSM5963668", "GSM5963669 GSM5963670 GSM5963671"),
 "GSE211253_p1": (s211253, "Rattus norvegicus", "unknown", "MCAO1 MCAO2 MCAO3 MCAO4", "Sham1 Sham2 Sham3")}
rows, gate = [], []
for cid, (load, sp, ph, s, k) in D.items():
    s, k = s.split(), k.split(); X = load()[s + k].astype(float)
    integer = bool((X.values >= 0).all() and np.allclose(X.values, np.round(X.values)) and X.values.max() > 100)
    est = bool(not integer and (X.values >= 0).all() and float(X.sum().median()) > 3e6); counts = integer or est
    if est: X = X.round()
    X, note = g["clean_ids"](X, counts)
    if est: note = (note + "; " if note else "") + "estimated counts rounded"
    if not counts: X = np.log2(X.clip(lower=0) + 1) if X.values.max() > 100 else X
    method = "DESeq2 (counts)" if counts else "limma (normalised table)"; groups = pd.Series(["stroke"] * len(s) + ["control"] * len(k), index=s + k)
    X[s + k].to_csv(os.path.join(OUT, "expr", cid + ".tsv.gz"), sep="\t", index_label="feature"); g["qc_metrics"](cid, X, groups, counts)
    res = g["deseq"](X, groups) if counts else g["limma"](X, groups); res.to_csv(os.path.join(OUT, cid + ".tsv.gz"), sep="\t", index_label="gene")
    rows.append(dict(contrast=cid, accession=cid.split("_")[0], species=sp, tissue="brain", phase=ph, n_stroke=len(s), n_control=len(k), method=method, id_type="symbol/other", genes=len(res), sig_fdr05=int((res.fdr < .05).sum()), status="ok", note=note))
    Z = np.log2(X / X.sum() * 1e6 + 1) if counts else X; Y = Z[(X > 0).all(axis=1)]; c = np.corrcoef(Y.values.T); med = float(np.median(c[np.triu_indices_from(c, 1)]))
    gate.append(dict(contrast=cid, genes_all_detected=len(Y), median_pairwise_r=round(med, 3), gate3="pass" if med >= .5 else "FAIL", libraries="; ".join(f"{x/1e6:.1f}M" for x in X.sum())))
    print(rows[-1], gate[-1], flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "DE_INDEX.csv"), index=False); pd.DataFrame(gate).to_csv(os.path.join(OUT, "GATE3_restored.csv"), index=False)
