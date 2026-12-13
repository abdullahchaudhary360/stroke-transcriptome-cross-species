"""Corrections after the sample-group audit of all analysed comparisons (13 Dec 2026). Same DE functions as the paper (de_p1.py).  python corrections2_de.py <rerun dir> -> research-data/de_corr2/
A group = list of archive samples; the expression matrix of the earlier run is re-used unless a loader is given.
 GSE162072_p1  the non-occluded arteries of the stroke rats had been counted as stroke samples: 5 occluded v 6 non-operated (was 11 v 6)
 GSE250245_p1  one sham pool had been split by hemisphere into two controls: now ipsilateral v contralateral of the two MCAO pools, paired"""
import os, sys, glob, gzip, numpy as np, pandas as pd
B = os.path.abspath(sys.argv[1]); ROOT = os.path.join(B, "research-data"); sys.path.insert(0, ROOT)
g = {"__name__": "de_lib", "__file__": os.path.join(ROOT, "de_p1.py")}; sys.argv = ["de_p1.py", ROOT]; exec(compile(open(g["__file__"], encoding="utf-8").read().split("\nif __name__")[0], "de_p1.py", "exec"), g)
OUT = os.path.join(ROOT, "de_corr2"); os.makedirs(os.path.join(OUT, "expr"), exist_ok=True); g["OUT"] = OUT; g["RSCRIPT"] = os.path.expanduser("~/.local/share/mamba/envs/p1r/bin/Rscript")
old = lambda c: pd.read_csv(os.path.join(B, "E_final", "de", "expr", c + ".tsv.gz"), sep="\t", index_col=0)
def s250245():
    from scipy.io import mmread; d = {}
    for f in sorted(glob.glob(os.path.join(B, "newdata", "GSE250245", "*_matrix.mtx.gz"))):
        G = pd.read_csv(f.replace("matrix.mtx", "features.tsv"), sep="\t", header=None); M = mmread(gzip.open(f)).tocsr(); assert M.shape[0] == len(G); d[os.path.basename(f).split("_")[0]] = pd.Series(np.asarray(M.sum(1)).ravel(), index=G[1]).groupby(level=0).sum(); print(os.path.basename(f), M.shape)
    return pd.DataFrame(d)
RAT = [(3358390, 3358394), (3358396, 3358400), (3358402, 3358405), (3358407, 3358411), (3358413, 3358417), (3358419, 3358423), (3358425, 3358429), (3358431, 3358435)]
def avg(c, G): X = old(c); return pd.DataFrame({k: X[[x for x in ("GSM%d" % i for i in v) if x in X]].mean(axis=1) for k, v in G.items()})   # repeated samples of one animal -> one value (log scale)
def s107983():
    L = [l.rstrip("\n").replace('"', "").split("\t") for l in gzip.open(os.path.join(B, "newdata", "GSE107983", "GSE107983_series_matrix.txt.gz"), "rt").read().split("!series_matrix_table_begin\n")[1].split("!series_matrix_table_end")[0].splitlines()]; X = pd.DataFrame(L[1:], columns=L[0]).set_index("ID_REF").astype(float); X.index = X.index.astype(str); return X[X.index.isin(old("GSE107983_p1").index.astype(str))]
def s244016():
    d = {}
    for f in sorted(glob.glob(os.path.join(B, "newdata", "GSE244016", "GSM*.txt.gz"))): x = pd.read_csv(f, sep="\t", header=None, index_col=0); d[os.path.basename(f).split("_")[0]] = pd.to_numeric(x.iloc[:, 0], errors="coerce").dropna()
    X = pd.DataFrame(d).dropna(); return X[~X.index.astype(str).str.startswith("__")]
w = str.split; r = lambda a, b: ["GSM%d" % i for i in range(a, b + 1)]; MM, RR, HH = "Mus musculus", "Rattus norvegicus", "Homo sapiens"; AR, CT, NT, PB = "limma (array, series matrix, quantile-normalised)", "DESeq2 (counts)", "limma (normalised table)", "DESeq2 (pseudobulk all cells)"; ib = " + individual block"
D = {  # contrast: loader, species, tissue, phase, stroke, control, method, animal of each sample
 "GSE162072_p1": (None, RR, "brain", "acute", r(4932668, 4932672), r(4932656, 4932661), AR, None),
 "GSE250245_p1": (s250245, RR, "brain", "acute", w("GSM7976209 GSM7976211"), w("GSM7976208 GSM7976210"), PB + ib, w("m s m s")),
 "GSE107983_p1": (s107983, MM, "brain", "subacute", r(2885061, 2885064), r(2885065, 2885068), AR, None),   # replicate D had been left out
 "GSE131712_p1": (None, MM, "brain", "acute", r(3814510, 3814512), r(3814504, 3814506), NT, None),   # TIPARP knock-down animals removed from both arms
 "GSE131712_p2": (None, MM, "brain", "chronic", r(3814516, 3814518), r(3814504, 3814506), NT, None),
 "GSE107452_p2": (lambda: avg("GSE107452_p2", {"S1s": range(2867591, 2867602, 2), "S2s": range(2867603, 2867614, 2), "S1k": range(2867592, 2867603, 2), "S2k": range(2867604, 2867615, 2)}), "Macaca mulatta", "brain", "acute", w("S1s S2s"), w("S1k S2k"), AR + ib, w("1 2 1 2")),   # pieces averaged per monkey and side
 "GSE107452_p1": (lambda: avg("GSE107452_p1", {"S2s": range(2867616, 2867619), "S1s": range(2867620, 2867623), "S2k": [2867615], "S1k": [2867619]}), "Macaca mulatta", "blood", "acute", w("S1s S2s"), w("S1k S2k"), AR + ib, w("1 2 1 2")),   # draws averaged per monkey
 "GSE119121_p1": (lambda: avg("GSE119121_p1", {**{f"R{i}s": range(a, b + 1) for i, (a, b) in enumerate(RAT, 1)}, **{f"R{i}k": [a - 1] for i, (a, b) in enumerate(RAT, 1)}}), RR, "blood", "acute", [f"R{i}s" for i in range(1, 9)], [f"R{i}k" for i in range(1, 9)], AR + ib, list("12345678") * 2),   # draws averaged per rat
 "GSE116878_p2": (lambda: old("GSE116878_p2").join(old("GSE116878_p1")[r(3263256, 3263258)], how="inner"), MM, "brain", "acute", r(3263256, 3263258) + r(3263268, 3263270) + r(3263280, 3263282) + r(3263292, 3263294), r(3263244, 3263246), CT, None),   # all acute time points together; p1 is dissolved
 "GSE244016_p1": (s244016, MM, "brain", "acute", r(7804923, 7804925), r(7804917, 7804919), CT, None),   # was irradiated v sham-irradiated stroke; now sham-irradiated stroke v uninjured
 "GSE244016_p2": (s244016, MM, "brain", "subacute", r(7804929, 7804931) + r(7804935, 7804937), r(7804917, 7804919), CT, None),
 "GSE4206_p1": (None, RR, "brain", "acute", w("GSM95954 GSM95955"), w("GSM95952 GSM95953"), AR, None),   # candesartan pools removed
 "GSE298799_p3": (None, MM, "brain", "unknown", r(9054007, 9054015), r(9053999, 9054006), CT, None),   # only the sorted fraction that the control arm also has
 "GSE210512_p1": (None, RR, "blood", "acute", w("GSM6431575 GSM6431578 GSM6431581"), w("GSM6431584 GSM6431587 GSM6431590"), AR, None),   # samples named vehicle (code D) may be the drug arm
 "GSE210512_p2": (None, RR, "brain", "acute", w("GSM6431576 GSM6431579 GSM6431582"), w("GSM6431585 GSM6431588 GSM6431591"), AR, None)}
rows, gate = [], []
for cid, (load, sp, ti, ph, s, k, method, animal) in D.items():
    X = (load() if load else old(cid))[s + k].astype(float); counts = method.startswith("DESeq2"); q = method.startswith("limma (array"); X, note = g["clean_ids"](X, counts); groups = pd.Series(["stroke"] * len(s) + ["control"] * len(k), index=s + k)
    if counts: assert np.allclose(X, X.round(), atol=.5); X = X.round()
    block = pd.Series(animal, index=s + k) if animal else None
    X.to_csv(os.path.join(OUT, "expr", cid + ".tsv.gz"), sep="\t", index_label="feature"); g["qc_metrics"](cid, X, groups, counts, q)
    t = g["deseq"](X, groups, block) if counts else g["limma"](X, groups, block, quantile=q); t.to_csv(os.path.join(OUT, cid + ".tsv.gz"), sep="\t", index_label="gene")
    o = pd.read_csv(os.path.join(B, "E_final", "de", cid + ".tsv.gz"), sep="\t", index_col=0); i = t.index.intersection(o.index)
    rows.append(dict(contrast=cid, accession=cid.split("_")[0], species=sp, tissue=ti, phase=ph, n_stroke=len(s), n_control=len(k), method=method, id_type="probe" if q else "symbol/other", genes=len(t), sig_fdr05=int((t.fdr < .05).sum()), status="ok", note="sample-group audit 13 Dec 2026; " + note))
    Z = np.log2(X / X.sum() * 1e6 + 1) if counts else X; Y = Z[(X > 0).all(axis=1)]; c = np.corrcoef(Y.values.T); med = float(np.median(c[np.triu_indices_from(c, 1)]))
    gate.append(dict(contrast=cid, genes_all_detected=len(Y), median_pairwise_r=round(med, 3), gate3="pass" if med >= .5 else "FAIL", r_with_old_log2fc=round(float(t.log2fc[i].corr(o.log2fc[i], method="spearman")), 3))); print(rows[-1], gate[-1], "\n", flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "DE_INDEX.csv"), index=False); pd.DataFrame(gate).to_csv(os.path.join(OUT, "GATE3_corr2.csv"), index=False)
