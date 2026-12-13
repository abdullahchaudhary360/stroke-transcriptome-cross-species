#!/usr/bin/env python3
"""Paper 1, step 1 of the analysis: per-contrast differential expression for every QC-clean contrast (registered methods, as in the pilot).
   python de_p1.py research-data     -> de/<contrast>.tsv.gz (native gene ids) + de/DE_INDEX.csv
Counts (integer, max>100) -> PyDESeq2 Wald (unshrunken log2FC + SE); log-scale arrays / normalised tables -> limma (Bioconductor, via Rscript) moderated t.
Samples removed at QC (REMOVE) are excluded. Single-cell = all-cell pseudobulk here (cell-class split is a later, registered step)."""
import csv, os, sys, traceback
import numpy as np, pandas as pd
ROOT = sys.argv[1] if len(sys.argv) > 1 else r"research-data"
sys.argv = [sys.argv[0], ROOT]
import qc_p1 as A                                      # series-matrix loader
exec(open(os.path.join(ROOT, "qc_p1_stage2.py"), encoding="utf-8").read().split("def main():")[0])  # stage-2 loaders (load, load_manual, read_table)
OUT = os.path.join(ROOT, "de"); os.makedirs(OUT, exist_ok=True)
RSCRIPT = os.environ.get("RSCRIPT", r"D:\R\bin\Rscript.exe")

def geo2r_log(v):
    """GEO2R rule for deciding that array values are NOT yet log-transformed (quantiles 0, 25, 50, 75, 99, 100 %)."""
    qx = np.nanquantile(v, [0, .25, .5, .75, .99, 1.0])
    return bool((qx[4] > 100) or (qx[5] - qx[0] > 50 and qx[1] > 0) or (qx[1] > 0 and qx[1] < 1 and qx[3] > 1 and qx[3] < 2))

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)

SIDE = r"(?i)\b(ipsi\w*|contra\w*|il|cl|left|right|lesion(ed)?|non-?lesion\w*|hemisphere|side|stroke|mcao|sham|control)\b"
def pairs(titles, s, k):
    """individual id per sample from its title; None unless every stroke sample has exactly one partner.
    1) side/group words removed by the fixed list; 2) if that fails: words present in EVERY title of one arm and in NO title of the other arm
    are arm words (e.g. 'infarct', 'core', 'peri') and are removed; the remaining keys must still match one-to-one (no guessing)."""
    def ok(key): return all(key.values()) and len(set(key[g] for g in s)) == len(s) and sorted(key[g] for g in s) == sorted(key[g] for g in k)
    key = {g: re.sub(r"[^a-z0-9]", "", re.sub(SIDE, "", titles.get(g, "")).lower()) for g in s + k}
    if ok(key): return pd.Series(key)
    tok = {g: [t for t in re.split(r"[^a-z0-9]+", titles.get(g, "").lower()) if t] for g in s + k}
    ws, wk = [set(tok[g]) for g in s], [set(tok[g]) for g in k]
    arm = (set.intersection(*ws) - set.union(*wk)) | (set.intersection(*wk) - set.union(*ws)) if ws and wk else set()
    key = {g: "_".join(t for t in tok[g] if t not in arm) for g in s + k}
    return pd.Series(key) if arm and ok(key) else None

def deseq(counts, groups, block=None, cov=None):
    from pydeseq2.dds import DeseqDataSet; from pydeseq2.ds import DeseqStats
    meta = pd.DataFrame({"group": groups}); cts = counts[meta.index].T.round().astype(int); cts = cts.loc[:, cts.sum(0) > 0]
    if block is not None: meta["individual"] = block[meta.index].astype(str)
    if cov is not None: meta["cov"] = cov[meta.index].astype(str)
    dds = DeseqDataSet(counts=cts, metadata=meta, design="~individual + group" if block is not None else ("~cov + group" if cov is not None else "~group"), quiet=True, n_cpus=4); dds.deseq2()
    st = DeseqStats(dds, contrast=["group", "stroke", "control"], quiet=True, n_cpus=4); st.summary(); r = st.results_df
    return pd.DataFrame({"log2fc": r.log2FoldChange, "se": r.lfcSE, "stat": r.stat, "p": r.pvalue, "fdr": r.padj, "mean_expr": r.baseMean})

def limma(expr, groups, block=None, quantile=False, cov=None):
    """registered limma, run in R (Bioconductor limma) via Rscript; paired -> duplicateCorrelation block."""
    import subprocess, tempfile
    s = list(groups.index); e = expr[s].dropna(); e = e[e.var(axis=1) > 0]
    with tempfile.TemporaryDirectory(dir=OUT) as t:
        fe, fm, fo = (os.path.join(t, x) for x in ("e.tsv", "m.tsv", "o.tsv"))
        e.to_csv(fe, sep="\t"); pd.DataFrame({"sample": s, "group": groups.to_numpy(), "individual": block[s].to_numpy() if block is not None else "NA", "cov": cov[s].to_numpy() if cov is not None else "NA"}).to_csv(fm, sep="\t", index=False)
        r = subprocess.run([RSCRIPT, os.path.join(ROOT, "limma_de.R"), fe, fm, fo] + (["quantile"] if quantile else []), capture_output=True, text=True)
        if r.returncode: raise RuntimeError("limma R: " + r.stderr[-300:])
        out = pd.read_csv(fo, sep="\t", index_col=0)
    assert len(out) == len(e) and out.p.between(0, 1).all(), "limma output check failed"
    return out

_TX = {}
def tx2gene():
    """Ensembl transcript id -> gene id (all species tables in annotation/, release 116)."""
    if not _TX:
        import glob
        for f in glob.glob(os.path.join(ROOT, "annotation", "*_ids.tsv.gz")):
            t = pd.read_csv(f, sep="\t", usecols=["gene_id", "transcript_id"]).dropna(); _TX.update(zip(t.transcript_id, t.gene_id))
    return _TX

def clean_ids(X, counts):
    """Uniform feature ids before DE: strip quotes and 'gene-'/'gene:' prefixes; Ensembl ids -> bare stable id (no version, no '_Symbol' tail);
    transcript-level tables -> gene level (sum, valid for counts and TPM). Duplicates after cleaning: sum (counts) / mean (other). Returns (X, note)."""
    idx = pd.Index(X.index.astype(str).str.strip().str.strip("'\"")).str.replace(r"^gene[-:]", "", regex=True)
    ens = idx.str.extract(r"^(ENS[A-Z]*[GT]\d{11})", expand=False); idx = pd.Index(np.where(ens.notna(), ens, idx)); note = []
    if (idx.str.match(r"^ENS[A-Z]*T\d{11}$")).mean() > .5:
        if not counts and np.nanmax(X.values) <= 100: raise ValueError("transcript-level table on log scale: summing to genes is invalid")
        m = tx2gene(); g = pd.Series(idx).map(m); hit = g.notna().mean(); hitw = float(X[g.notna().values].values.sum() / X.values.sum())
        if hitw < .9: raise ValueError(f"transcript ids: only {hitw:.0%} of reads ({hit:.0%} of ids) map to Ensembl genes (releases 116 + 104)")
        X = X[g.notna().values].groupby(g.dropna().values).sum(); idx = X.index; note.append(f"transcripts->genes ({hit:.1%} of ids, {hitw:.1%} of reads mapped)")
    X = X.copy(); X.index = idx
    sp = X.index.str.match(r"^(ERCC-\d|__)")  # ERCC spike-ins and HTSeq summary rows (__no_feature etc.) are not genes
    if sp.any(): note.append(f"{int(sp.sum())} spike-in/summary rows removed"); X = X[~sp]
    if X.index.duplicated().any(): note.append(f"{int(X.index.duplicated().sum())} duplicate ids merged"); X = X.groupby(level=0).sum() if counts else X.groupby(level=0).mean()
    return X, "; ".join(note)

def qc_metrics(cid, X, groups, counts, quantile=False):
    """Per-sample QC on the exact matrix used for DE -> de/qc_metrics/<cid>.tsv (PCA on top-1000 variable genes, correlations, library size)."""
    s = list(groups.index); Y = X[s].astype(float)
    if counts: lib = Y.sum(0); Y = np.log2(Y / lib * 1e6 + 1)
    else: lib = pd.Series(np.nan, index=s)
    Y = Y[np.isfinite(Y).all(1)]
    if quantile: Y = pd.DataFrame(np.sort(Y.values, 0).mean(1)[np.argsort(np.argsort(Y.values, 0, kind="stable"), 0)], index=Y.index, columns=Y.columns)  # as limma normalizeBetweenArrays
    Y = Y[Y.mean(1) >= Y.mean(1).median()]  # expressed genes only (upper half by mean); unexpressed zeros would deflate correlations in sparse RNA-seq
    V = Y.loc[Y.var(1).sort_values().index[-1000:]]; V = V.sub(V.mean(1), axis=0)
    u, sv, vt = np.linalg.svd(V.values, full_matrices=False); var = sv**2 / (sv**2).sum(); R = np.corrcoef(Y.values.T)
    own = [np.mean([R[i, j] for j in range(len(s)) if j != i and groups.iloc[j] == groups.iloc[i]]) for i in range(len(s))]
    out = pd.DataFrame({"sample": s, "group": groups.values, "PC1": vt[0] * sv[0], "PC2": vt[1] * sv[1], "PC1_var": var[0], "PC2_var": var[1],
                        "median": Y.median(0).values, "mean_r_own_group": own, "library_size": lib.values, "genes_used": len(Y)})
    os.makedirs(os.path.join(OUT, "qc_metrics"), exist_ok=True); out.to_csv(os.path.join(OUT, "qc_metrics", f"{cid}.tsv"), sep="\t", index=False)

def main():
    L = list(csv.DictReader(open(os.path.join(QC, "QC_LOG.csv"), encoding="utf-8"))); per = {}
    for r in L: per.setdefault(r["contrast"], []).append(r)
    clean = [c for c, rs in per.items() if not ({"FAIL", "DROP", "MANUAL"} & {r["result"] for r in rs})
             and not any(r["result"] == "pending" and r["check"] in ("expression_qc", "scale_consistency", "expr_values") for r in rs)]
    aset = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(META, "ANALYSIS_SET.csv"), encoding="utf-8"))}
    gs = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(META, "contrasts_by_phase_gsms.csv"), encoding="utf-8"))}
    import glob, json
    CT = {r["contrast_id"]: r["control_type"] for r in csv.DictReader(open(os.path.join(META, "contrasts_by_phase.csv"), encoding="utf-8"))} if os.path.exists(os.path.join(META, "contrasts_by_phase.csv")) else {}
    globals()["CT"] = CT
    fo = os.path.join(ROOT, "mapping", "verified_overrides.json"); OVR = json.load(open(fo, encoding="utf-8")) if os.path.exists(fo) else {"exclude": {}, "arms": {}}
    globals()["OVR"] = OVR
    MAN = {k: v for f in sorted(glob.glob(os.path.join(ROOT, "mapping", "mapping_*.json"))) for k, v in json.load(open(f, encoding="utf-8")).items()
           if v.get("status") == "mapped" and v.get("confidence") == "high"}
    fi = os.path.join(OUT, "DE_INDEX.csv"); prev = list(csv.DictReader(open(fi, encoding="utf-8"))) if os.path.exists(fi) else []
    if prev:  # retry errors: keep only finished rows
        with open(fi, "w", newline="", encoding="utf-8") as fh: w = csv.DictWriter(fh, list(prev[0])); w.writeheader(); w.writerows(r for r in prev if r["status"] == "ok")
    redo = {r["contrast"] for r in prev if "contralateral" in CT.get(r["contrast"], "") and "individual block" not in r.get("method", "") and "not reported" not in r.get("method", "")}
    if redo:  # paired contrasts first run without blocking: redo them
        with open(fi, "w", newline="", encoding="utf-8") as fh: w = csv.DictWriter(fh, list(prev[0])); w.writeheader(); w.writerows(r for r in prev if r["status"] == "ok" and r["contrast"] not in redo)
    idx, done = [], {r["contrast"] for r in prev if r["status"] == "ok" and r["contrast"] not in redo}
    for cid in sorted(clean):
        if cid in done: continue
        a = aset[cid]; acc = a["accession"]; rs = per[cid]
        removed = {x for r in rs if r["result"] == "REMOVE" for x in r["detail"].split(";") if x}
        arm = OVR["arms"].get(cid, {"stroke": gs[cid]["stroke_gsms"].split(";"), "control": gs[cid]["control_gsms"].split(";")})
        s = [g for g in arm["stroke"] if g not in removed]; k = [g for g in arm["control"] if g not in removed]
        row = dict(contrast=cid, accession=acc, species=a["species"], tissue=a["tissue_class"], phase=a["phase"], n_stroke=len(s), n_control=len(k))
        try:
            idnote = ""
            if any(r["check"] == "intensity_outlier" for r in rs):  # array via series matrix
                meta, expr, _ = A.series_matrix(acc); common = sorted(set.intersection(*(set(expr[g][0]) for g in s + k)))
                X = pd.DataFrame({g: pd.Series(expr[g][1], index=expr[g][0]).groupby(level=0).mean().reindex(common) for g in s + k})
                ctrl = X.index.astype(str).str.match(r"^(ERCC-|\(\+\)|\(-\)|AFFX|DarkCorner|GE_BrightCorner|BrightCorner|NegativeControl|Negative|ETG|E1A_|ILMN_Controls|HTA2-neg|HTA2-pos|MG-1-neg|RG-1-neg|.*-neg-\d)", case=False)
                X = X[~ctrl]; idnote = f"{int(ctrl.sum())} vendor control probes removed" if ctrl.any() else ""  # spike-ins / control spots are not genes
                tf = OVR.get("transform", {}).get(cid)
                if tf == "log10_ratio": X = X * np.log2(10); idnote += "; values are log10 test/reference ratios (GEO VALUE definition) -> x log2(10)"
                elif geo2r_log(X.values): X = np.log2(X.where(X > 0))  # GEO2R auto-log rule and transform (log2, values <= 0 -> NA); correct also for ratio-to-median data
                method, idtype = "limma (array, series matrix, quantile-normalised)", "probe"
            else:
                sheet = {r["gsm"]: r for r in csv.DictReader(open(os.path.join(META, "sample_sheets", f"{acc}.tsv"), encoding="utf-8"), delimiter="\t")}
                X, why, sc = load_manual(acc, dict(MAN[cid], map={g: v for g, v in MAN[cid]["map"].items() if g in s + k}), s + k) if cid in MAN else load(acc, [f for f in a["data_files"].split(";") if "series_matrix" not in f], s + k, {g: v["title"] for g, v in sheet.items()})
                if X is None: raise ValueError(why)
                integer = bool((X.values >= 0).all() and np.allclose(X.values, np.round(X.values)) and X.values.max() > 100)
                est = bool(not integer and (X.values >= 0).all() and float(X.sum().median()) > 3e6)  # estimated counts (RSEM/Salmon/featureCounts fractions): library-size scale, not TPM/CPM/FPKM (<= ~1e6)
                counts = integer or est
                if est: X = X.round()  # tximport convention: estimated counts rounded for DESeq2
                X, idnote = clean_ids(X, counts)
                if est: idnote = (idnote + "; " if idnote else "") + "estimated counts rounded"
                if counts: method = "DESeq2 (pseudobulk all cells)" if sc else "DESeq2 (counts)"
                else: X = np.log2(X.clip(lower=0) + 1) if X.values.max() > 100 else X; method = "limma (normalised table)"
                idtype = "ensembl" if str(X.index[0]).upper().startswith("ENS") else "symbol/other"
            groups = pd.Series(["stroke"] * len(s) + ["control"] * len(k), index=s + k)
            block = None
            if "contralateral" in CT.get(cid, "") or OVR["arms"].get(cid, {}).get("paired"):  # registered: paired designs block on the individual
                tl = {r["gsm"]: r["title"] for r in csv.DictReader(open(os.path.join(META, "sample_sheets", f"{acc}.tsv"), encoding="utf-8"), delimiter="\t")}
                if OVR["arms"].get(cid, {}).get("paired") and cid in MAN: tl = {g: str(v).split("::")[-1] for g, v in MAN[cid]["map"].items()}  # verified animal ids in column names
                block = pd.Series(OVR["arms"][cid]["individual"]) if OVR["arms"].get(cid, {}).get("individual") else pairs(tl, s, k)  # verified animal ids first
                method += " + individual block" if block is not None else " (paired design, individuals not reported -> unpaired, conservative)"
            cov = pd.Series(OVR["covariates"][cid]) if cid in OVR.get("covariates", {}) else None  # balanced covariate (age), registered moderator
            if cov is not None:
                ct = pd.crosstab(cov[s + k], groups); assert ct.shape[0] >= 2 and ct.shape[1] == 2 and (ct.values > 0).all(), f"covariate not balanced across arms: {ct.to_dict()}"
                method += " + covariate (" + "/".join(sorted(set(cov[s + k]))) + ")"
            os.makedirs(os.path.join(OUT, "expr"), exist_ok=True); X[s + k].to_csv(os.path.join(OUT, "expr", f"{cid}.tsv.gz"), sep="\t", index_label="feature")  # exact DE input (for the compendium)
            try: qc_metrics(cid, X, groups, method.startswith("DESeq2"), method.startswith("limma (array"))
            except Exception as e: print(cid, "qc_metrics failed:", e)
            res = deseq(X, groups, block, cov) if method.startswith("DESeq2") else limma(X, groups, block, quantile=method.startswith("limma (array"), cov=cov)
            res.to_csv(os.path.join(OUT, f"{cid}.tsv.gz"), sep="\t", index_label="gene")
            row.update(method=method, id_type=idtype, genes=len(res), sig_fdr05=int((res.fdr < .05).sum()), status="ok", note=idnote)
        except Exception as e:
            row.update(method="", id_type="", genes=0, sig_fdr05=0, status="error", note=f"{type(e).__name__}: {str(e)[:150]}")
        idx.append(row); print(cid, row["status"], row["method"], row["genes"], row["sig_fdr05"], row["note"][:80], flush=True)
        f = os.path.join(OUT, "DE_INDEX.csv"); new = not os.path.exists(f)
        with open(f, "a", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, list(row)); w.writeheader() if new else None; w.writerow(row)
    print("DE_DONE", len(idx), "new;", sum(r["status"] == "ok" for r in idx), "ok")

if __name__ == "__main__": main()
