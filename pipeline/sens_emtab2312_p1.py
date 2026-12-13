"""Paper 1 sensitivity 'human blood with E-MTAB-2312' (7 Dec 2026, after the internal review; exploratory).
E-MTAB-2312 (ArrayExpress only, Illumina HumanHT-12 v4, white blood cells) was found eligible in the final screening check.
Same registered steps as a GEO array: submitter-normalised values (GenomeStudio, as a series matrix) -> GEO2R log rule ->
Gate 2 QC (intensity, PCA > 3 SD, sex genes) -> limma (limma_de.R, joint quantile normalisation) -> genemap_p1.R ->
run_meta_p1.py restricted to blood, written to its own folder (primary results untouched).
Contrast: stroke vs healthy, both without obesity (6 vs 6); the obese arms are not used. Time since stroke not stated -> phase unknown.
   python sens_emtab2312_p1.py <root> <Rscript> <python>      (root = research-data)"""
import os, sys, io, hashlib, subprocess, urllib.request, tempfile
import numpy as np, pandas as pd

R, RS, PY = sys.argv[1:4]; S = os.path.join(R, "sens_emtab2312"); RAW = os.path.join(S, "raw"); DE = os.path.join(S, "de"); GM = os.path.join(S, "genemap")
for d in (RAW, DE, GM, os.path.join(S, "meta")): os.makedirs(d, exist_ok=True)
ACC, CID = "E-MTAB-2312", "E-MTAB-2312_p1"
BASE = "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/312/E-MTAB-2312/Files/"
STROKE = ["7677153059_A", "7677153059_D", "7677153059_F", "7677153059_G", "7677153059_I", "7677153062_C"]   # SDRF disease = stroke
CONTROL = ["7677153059_B", "7677153059_J", "7677153059_K", "7677153059_L", "7677153062_D", "7677153062_K"]  # SDRF disease = normal
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def get(url, f):
    for attempt in range(4):   # NCBI/EBI connections sometimes break off mid-file: retry
        if os.path.exists(f) and os.path.getsize(f) >= 1000: break
        try:
            with urllib.request.urlopen(url, timeout=300) as r, open(f + ".part", "wb") as o: o.write(r.read())
            os.replace(f + ".part", f)
        except Exception as e: say("download retry", attempt + 1, os.path.basename(f), type(e).__name__)
    if not os.path.exists(f): sys.exit("download failed: " + url)
    return hashlib.sha256(open(f, "rb").read()).hexdigest()

# 1. download (public) and record checksums
sums = {}
for n in ["E-MTAB-2312.sdrf.txt", "E-MTAB-2312.idf.txt"] + [g + "_norm.txt" for g in STROKE + CONTROL]:
    sums[n] = get(BASE + n, os.path.join(RAW, n))
gpl = os.path.join(R, "annotation", "GPL10558.annot.gz")   # GEO annotation of the Illumina HumanHT-12 v4 platform (NCBI gene symbols)
sums["GPL10558.annot.gz"] = get("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz", gpl)
with open(os.path.join(RAW, "SHA256SUMS.txt"), "w") as o: o.writelines(f"{h}  {n}\n" for n, h in sorted(sums.items()))
sd = pd.read_csv(os.path.join(RAW, "E-MTAB-2312.sdrf.txt"), sep="\t", dtype=str)
lab = dict(zip(sd["Source Name"], sd["Factor Value[disease]"])); sex = dict(zip(sd["Source Name"], sd["Characteristics[sex]"]))
assert all(lab[g] == "stroke" for g in STROKE) and all(lab[g] == "normal" for g in CONTROL), "arm labels differ from the SDRF"
say("arms (SDRF):", len(STROKE), "stroke,", len(CONTROL), "normal; sex stroke", [sex[g] for g in STROKE], "control", [sex[g] for g in CONTROL])

# 2. expression matrix (submitter-normalised VALUE), same handling as a series matrix in de_p1.py
cols = {}
for g in STROKE + CONTROL:
    t = pd.read_csv(os.path.join(RAW, g + "_norm.txt"), sep="\t", index_col=0); cols[g] = t[f"{g}.VALUE"].groupby(level=0).mean()
X = pd.DataFrame(cols).dropna(); s, k = STROKE, CONTROL
qx = np.nanquantile(X.values, [0, .25, .5, .75, .99, 1.0])
if (qx[4] > 100) or (qx[5] - qx[0] > 50 and qx[1] > 0) or (qx[1] > 0 and qx[1] < 1 and qx[3] > 1 and qx[3] < 2): X = np.log2(X.where(X > 0)).dropna()
say("probes", len(X), "| log2 range %.1f-%.1f" % (X.values.min(), X.values.max()))

# 3. Gate 2 QC, as qc_p1.py (intensity outlier = flag, PCA > 3 SD on PC1/PC2 = REMOVE)
Q = X.to_numpy(); g = list(X.columns)
spread = float(np.ptp(np.median(Q, 0)))
if spread > 1.0: Q = np.sort(Q, 0).mean(1)[np.argsort(np.argsort(Q, 0, kind="stable"), 0)]
med = np.median(Q, 0); mad = np.median(np.abs(med - np.median(med))) or 1e-9
off = [g[i] for i in np.where(np.abs(med - np.median(med)) > 3 * 1.4826 * mad)[0]]
V = Q[np.argsort(Q.var(1))[-1000:]]; V = V - V.mean(1, keepdims=True)
u, sv, vt = np.linalg.svd(V, full_matrices=False); pcs = vt[:2].T * sv[:2]; z = (pcs - pcs.mean(0)) / (pcs.std(0, ddof=1) + 1e-12)
out_pca = [g[i] for i in np.where((np.abs(z) > 3).any(1))[0]]
say("QC: medians within %.2f log2; intensity outliers %s; PCA > 3 SD %s" % (spread, off or "none", out_pca or "none"))
# sex genes vs label (XIST high in female, RPS4Y1 high in male)
import gzip
l = gzip.open(gpl, "rt", encoding="utf-8", errors="replace").read().split("\n"); b = l.index("!platform_table_begin"); e = l.index("!platform_table_end")
P = pd.read_csv(io.StringIO("\n".join(l[b + 1:e])), sep="\t", dtype=str, quoting=3)
sym = P.set_index("ID")["Gene symbol"].fillna("").str.strip(); sym = sym[(sym != "") & ~sym.str.contains(r"///|[ ;,|]")]   # probes with more than one gene dropped (genemap_p1.R rule)
def gene(n): ids = [i for i in sym.index[sym == n] if i in X.index]; return X.loc[ids].mean() if ids else None
xi, ry = gene("XIST"), gene("RPS4Y1"); bad = []
if xi is not None and ry is not None:
    call = {c: ("female" if xi[c] - ry[c] > 0 else "male") for c in g}; bad = [c for c in g if call[c] != sex[c]]
    say("sex genes vs label: mismatches", bad or "none")
s = [x for x in s if x not in out_pca]; k = [x for x in k if x not in out_pca]

# 4. limma, exactly the registered script
e = X[s + k].dropna(); e = e[e.var(axis=1) > 0]
with tempfile.TemporaryDirectory(dir=S) as td:
    fe, fm, fo = (os.path.join(td, x) for x in ("e.tsv", "m.tsv", "o.tsv"))
    e.to_csv(fe, sep="\t"); pd.DataFrame({"sample": s + k, "group": ["stroke"] * len(s) + ["control"] * len(k), "individual": "NA", "cov": "NA"}).to_csv(fm, sep="\t", index=False)
    r = subprocess.run([RS, os.path.join(R, "limma_de.R"), fe, fm, fo, "quantile"], capture_output=True, text=True)
    if r.returncode: sys.exit("limma failed: " + r.stderr[-400:])
    res = pd.read_csv(fo, sep="\t", index_col=0)
assert len(res) == len(e) and res.p.between(0, 1).all()
os.makedirs(os.path.join(DE, "expr"), exist_ok=True); X[s + k].to_csv(os.path.join(DE, "expr", CID + ".tsv.gz"), sep="\t", index_label="feature")
res.to_csv(os.path.join(DE, CID + ".tsv.gz"), sep="\t", index_label="gene")
row = dict(contrast=CID, accession=ACC, species="Homo sapiens", tissue="blood", phase="unknown", n_stroke=len(s), n_control=len(k),
           method="limma (array, ArrayExpress processed values, quantile-normalised)", id_type="probe", genes=len(res), sig_fdr05=int((res.fdr < .05).sum()), status="ok", note="GPL10558 platform table (idmap)")
pd.DataFrame([row]).to_csv(os.path.join(DE, "DE_INDEX.csv"), index=False)
say("DE:", len(res), "probes,", row["sig_fdr05"], "at FDR < 0.05")

# 5. probe -> gene: GEO platform table GPL10558 with the genemap_p1.R rule (probes with more than one gene dropped); used as idmap
pd.DataFrame({"feature": sym.index, "symbol": sym.values}).to_csv(os.path.join(R, "annotation", f"idmap_{ACC}.tsv"), sep="\t", index=False)
r = subprocess.run([RS, os.path.join(R, "genemap_p1.R"), R, "ensembl", DE, GM], capture_output=True, text=True); say(r.stdout.strip()[-300:])
if r.returncode: sys.exit("genemap failed: " + r.stderr[-400:])
a = pd.read_csv(os.path.join(R, "genemap", "LONG.tsv.gz"), sep="\t"); b = pd.read_csv(os.path.join(GM, "LONG.tsv.gz"), sep="\t")
assert list(a.columns) == list(b.columns) and set(b.contrast) == {CID} and len(b) > 5000 and CID not in set(a.contrast)
LW = os.path.join(S, "LONG_withEMTAB2312.tsv.gz"); pd.concat([a, b]).to_csv(LW, sep="\t", index=False); say("LONG +", len(b), "human genes")

# 6. analysis set with one added row (own copy; the primary meta/ANALYSIS_SET.csv is not changed)
A = pd.read_csv(os.path.join(R, "meta", "ANALYSIS_SET.csv"), dtype=str)
add = {c: "" for c in A.columns}; add.update(accession=ACC, contrast_id=CID, species="Homo sapiens", tissue_cell="white blood cells", tissue_class="blood", phase="unknown",
     phase_detail="stroke survivors; time since stroke not stated", n_stroke=str(len(s)), n_control=str(len(k)), comparator="healthy_control", platform="microarray",
     files_note="ArrayExpress processed values (GenomeStudio average normalisation)", data_files=";".join(x + "_norm.txt" for x in STROKE + CONTROL), file_urls=BASE)
pd.concat([A, pd.DataFrame([add])]).to_csv(os.path.join(S, "meta", "ANALYSIS_SET.csv"), index=False)

# 7. blood pooling with the dataset, own output folder
env = {**os.environ, "PYTHONIOENCODING": "utf-8", "P1_OUT": "meta_out_blood", "P1_TISSUE": "blood"}
r = subprocess.run([PY, "-s", "-W", "ignore", os.path.join(R, "run_meta_p1.py"), S, LW], cwd=R, env=env, capture_output=True, text=True)
open(os.path.join(S, "run_meta.log"), "w", encoding="utf-8").write(r.stdout + r.stderr)
if r.returncode: sys.exit("run_meta failed, see run_meta.log")

# 8. what changes: compared with the same blood-only run without it (sens_check_blood_same)
N = pd.read_csv(os.path.join(S, "meta_out_blood", "CONCORDANCE.csv")); O = pd.read_csv(os.path.join(R, "sens_check_blood_same", "CONCORDANCE.csv"))
key = ["animal", "human"]; keep = key + ["k_animal", "k_human", "metric", "estimate", "ci_lo", "ci_hi", "raw_spearman", "rel_human", "n_genes"]; N, O = N[keep], O[keep]
M = N.merge(O, on=key, how="outer", suffixes=("_with", "_without")); M.to_csv(os.path.join(S, "CONCORDANCE_with_vs_without.csv"), index=False)
say(M[key + ["k_human_without", "k_human_with", "estimate_without", "estimate_with", "raw_spearman_without", "raw_spearman_with", "rel_human_without", "rel_human_with"]].round(3).to_string())
# agreement of the new dataset with each other human blood dataset (Spearman of log2FC on shared genes)
L = pd.read_csv(LW, sep="\t"); U = pd.read_csv(os.path.join(S, "meta_out_blood", "USED_CONTRASTS.csv"))
hb = U[U.stratum.str.startswith("Homo_sapiens|blood|all")].contrast.tolist(); W = L[L.contrast.isin(hb)].pivot_table(index="gene_human", columns="contrast", values="log2fc")
rho = W.corr(method="spearman", min_periods=2000); say("human blood datasets in the pooled profile:", len(hb))
say("Spearman of E-MTAB-2312 with each other human blood dataset:", rho[CID].drop(CID).round(3).to_dict() if CID in rho else "n/a")
off_diag = rho.where(~np.eye(len(rho), dtype=bool)); say("median pairwise Spearman among human blood datasets: %.3f (without E-MTAB-2312: %.3f)" % (
    np.nanmedian(off_diag.values), np.nanmedian(off_diag.drop(index=CID, columns=CID).values) if CID in rho else np.nan))
import shutil   # the same output under the name the summary tables and Supplementary Fig. S2 look for (sens_*)
D = os.path.join(R, "sens_blood_with_EMTAB2312"); shutil.rmtree(D, ignore_errors=True); shutil.copytree(os.path.join(S, "meta_out_blood"), D)
open(os.path.join(S, "SENS_EMTAB2312_SUMMARY.txt"), "w", encoding="utf-8").write("\n".join(LOG) + "\n")
print("SENS_EMTAB2312_END")
