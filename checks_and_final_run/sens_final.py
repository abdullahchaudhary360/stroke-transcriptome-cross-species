"""Sensitivity runs that run_final.sh does not make, and the platform label of GSE191183 ("not in GEO inventory" is not a platform).   python code/sens_final.py   (root = E_final)"""
import os, sys, subprocess, shutil, pandas as pd
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R = f"{B}/E_final"; RD = f"{B}/research-data"; PY = sys.executable; rd = pd.read_csv
def run(*a, **env):
    r = subprocess.run([PY, *a], cwd=R, env={**os.environ, "OMP_NUM_THREADS": "1", "PYTHONWARNINGS": "ignore", **env}, capture_output=True, text=True); print(" ".join(os.path.basename(x) for x in a[:3]), env, "rc", r.returncode, flush=True); assert r.returncode == 0, r.stderr[-800:]
# 1 platform label, meta-regression, Holm
f = f"{R}/meta/ANALYSIS_SET.csv"; A = rd(f, dtype=str, keep_default_na=False); bad = A.platform.str.startswith("bulk RNA-seq (not"); print("relabelled", A.contrast_id[bad].tolist()); A.loc[bad, "platform"] = "bulk RNA-seq"; A.to_csv(f + ".tmp", index=False); os.replace(f + ".tmp", f)
run("metareg_p1.py", R); run("p1_amend3.py", R, "holm"); run("p1_amend3.py", R, "bh")
# 2 gene tables: only genes that are also one-to-one in HCOP; human blood with two further datasets
L = rd(f"{R}/genemap/LONG.tsv.gz", sep="\t"); rs = os.path.expanduser("~/.local/share/mamba/envs/p1r/bin/Rscript"); G = f"{R}/genemap"
open(f"{G}/hcop.R", "w").write('''h <- unique(readLines(file.path(commandArgs(TRUE)[1], "human_genes.txt")))
for (s in c("mouse", "rat")) { o <- babelgene::orthologs(h, species = s, human = TRUE, min_support = 2, top = FALSE); o <- unique(o[, c("human_symbol", "symbol")]); o <- o[!is.na(o$symbol) & !grepl("^(ENS|LOC)", o$symbol), ]; b <- unique(babelgene::orthologs(setdiff(unique(o$symbol), c(NA, "")), species = s, human = FALSE, min_support = 2, top = FALSE)[, c("human_symbol", "symbol")])
  b <- b[!is.na(b$symbol), ]; k1 <- names(which(table(o$human_symbol) == 1)); k2 <- names(which(table(b$symbol) == 1)); o <- o[o$human_symbol %in% k1 & o$symbol %in% k2, ]; writeLines(o$human_symbol, file.path(commandArgs(TRUE)[1], paste0("hcop_", s, ".txt"))); cat(s, nrow(o), "\\n") }''')
open(f"{G}/human_genes.txt", "w").write("\n".join(sorted(set(L.gene_human.astype(str))))); r = subprocess.run([rs, f"{G}/hcop.R", G], capture_output=True, text=True); print(r.stdout, r.stderr[-300:]); assert r.returncode == 0
ok = {s: set(open(f"{G}/hcop_{k}.txt").read().split()) for s, k in (("Mus musculus", "mouse"), ("Rattus norvegicus", "rat"))}; keep = pd.Series(True, index=L.index)
for s, g in ok.items(): assert len(g) > 10000, (s, len(g)); i = L.species == s; keep[i] = L.gene_human[i].isin(g)
L[keep].to_csv(f"{G}/LONG_HCOP.tsv.gz", sep="\t", index=False); extra = []
X = f"{R}/_sensroot"; os.makedirs(f"{X}/meta", exist_ok=True); shutil.copytree(f"{R}/de", f"{X}/de", dirs_exist_ok=True, ignore=lambda d, n: [x for x in n if x != "DE_INDEX.csv"])
old = rd(f"{RD}/sens_emtab2312/meta/ANALYSIS_SET.csv", dtype=str, keep_default_na=False); rows = old[old.accession.isin(["E-MTAB-2312", "GSE199819"]) & ~old.contrast_id.isin(A.contrast_id)]
if "GSE199819" not in set(rows.accession) | set(A.accession):
    for p in (f"{RD}/meta/ANALYSIS_SET.csv", f"{RD}/meta/ANALYSIS_SET_excluded.csv"):
        if os.path.exists(p): q = rd(p, dtype=str, keep_default_na=False); rows = pd.concat([rows, q[q.accession == "GSE199819"]])
A2 = pd.concat([A, rows])[A.columns].fillna(""); 
def need(c, **kw):
    global A2
    if c not in set(A2.contrast_id): A2 = pd.concat([A2, pd.DataFrame([{**{k: "" for k in A.columns}, "contrast_id": c, **kw}])])
need("GSE199819_p1", accession="GSE199819", species="Homo sapiens", tissue_class="blood", phase="unknown", platform="bulk RNA-seq", n_stroke="0", n_control="0"); A2.to_csv(f"{X}/meta/ANALYSIS_SET.csv", index=False)
for nm, src in (("sens_blood_with_GSE199819", f"{RD}/genemap_s199819/LONG_with199819.tsv.gz"), ("sens_blood_with_EMTAB2312", f"{RD}/sens_emtab2312/LONG_withEMTAB2312.tsv.gz")):
    acc = "GSE199819" if "199819" in nm else "E-MTAB-2312"; s = rd(src, sep="\t"); e = s[s.contrast.astype(str).str.startswith(acc)]; assert e.contrast.nunique() == 1 and len(e) > 5000, (nm, e.contrast.unique()); c = e.contrast.iloc[0]
    i = A2.contrast_id == c; assert i.sum() == 1, c; A2.loc[i, ["n_stroke", "n_control"]] = [str(int(e.n_stroke.iloc[0])), str(int(e.n_control.iloc[0]))]; A2.to_csv(f"{X}/meta/ANALYSIS_SET.csv", index=False)
    pd.concat([L[~L.contrast.isin([c])], e]).to_csv(f"{X}/LONG_{acc}.tsv.gz", sep="\t", index=False); extra.append((nm, f"{X}/LONG_{acc}.tsv.gz"))
for nm, long in extra: run("run_meta_p1.py", X, long, P1_OUT=nm, P1_TISSUE="blood"); os.makedirs(f"{R}/{nm}", exist_ok=True); shutil.copy(f"{X}/{nm}/CONCORDANCE.csv", f"{R}/{nm}/CONCORDANCE.csv")
# 3 the other runs
run("run_meta_p1.py", R, P1_OUT="sens_blood_without_GSE16561", P1_TISSUE="blood", P1_EXCLUDE="GSE16561"); run("run_meta_p1.py", R, P1_OUT="sens_array_only", P1_PLATFORM="array"); run("run_meta_p1.py", R, P1_OUT="sens_sequencing_only", P1_PLATFORM="seq")
run("run_meta_p1.py", R, P1_OUT="sens_without_largest_dataset", P1_DROP_LARGEST="1", P1_TISSUE="blood"); p = f"{R}/sens_without_largest_dataset/CONCORDANCE.csv"; pd.concat([rd(p), rd(f"{R}/sens_nolargest/CONCORDANCE.csv")]).to_csv(p, index=False)
run("run_meta_p1.py", R, P1_OUT="sens_brain_without_GSE56267", P1_TISSUE="brain", P1_EXCLUDE="GSE56267"); run("run_meta_p1.py", R, f"{G}/LONG_HCOP.tsv.gz", P1_OUT="sens_hcop_orthologues")
run("figdata_p1.py", R); p = f"{R}/meta_out/SENS_SUMMARY.csv"; S = rd(p); S = S[~S.run.isin(["sens_array", "sens_seq", "sens_nolargest"])]; S.to_csv(p, index=False); print(S[["run", "animal", "k_animal", "k_human", "raw_spearman", "estimate"]].round(3).to_string()); print("SENS_FINAL_DONE")
