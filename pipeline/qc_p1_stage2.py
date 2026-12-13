#!/usr/bin/env python3
"""Paper 1 QC stage 2 (non-series-matrix data). Runs on the PC after qc_p1.py:  python qc_p1_stage2.py research-data
For every contrast whose Gate 2 is 'pending (stage 2 ...)': load its GEO files (tables, RAW tar per-sample files, 10x matrices),
map columns -> arm GSMs (GSM id, then exact title, then title tokens; anything unmapped = FAIL, never guessed),
then Gate 2: library size (>3 MAD on log scale = flag), genes detected, correlation, PCA >3 SD (registered removal), sex genes vs label.
Appends to qc/QC_LOG.csv (replacing the 'pending' line) and writes qc/<GSE>/<contrast>_qc_panel.pdf|png."""
import csv, gzip, io, os, re, sys, tarfile
from scipy import sparse
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = sys.argv[1] if len(sys.argv) > 1 else r"research-data"; META, GEO, QC = (os.path.join(ROOT, d) for d in ("meta", "P1-GEO", "qc"))
plt.style.use(os.path.join(META, "nature.mplstyle")); COL = {"stroke": "#D55E00", "control": "#0072B2"}
FEMALE = {"xist", "ensmusg00000086503", "ensg00000229807"}
MALE = {"ddx3y", "kdm5d", "uty", "eif2s3y", "rps4y1", "ensmusg00000069045", "ensmusg00000056673", "ensmusg00000068457", "ensmusg00000069049",
        "ensg00000129824", "ensg00000067048", "ensg00000012817"}
norm = lambda t: re.sub(r"[^a-z0-9]", "", str(t).lower())

def read_table(name, raw):
    """bytes -> DataFrame (genes x columns) or None. Handles gz, csv/tsv/txt, xls(x)."""
    if name.endswith(".gz"): raw = gzip.decompress(raw); name = name[:-3]
    if re.search(r"\.(gtf|gff3?|h5|bam)$", name): return None  # annotation/binary, not a gene x sample table
    try:
        if re.search(r"\.xlsx?$", name):
            try: df = pd.read_excel(io.BytesIO(raw))
            except Exception: df = pd.read_csv(io.BytesIO(raw), sep=None, engine="python")  # some ".xls.gz" are plain text
        else:
            first = raw.split(b"\n", 1)[0]
            skip = 1 if first.startswith(b"# Program") or (first.startswith(b"#") and first.count(b"\t") < 2) else 0  # featureCounts banner line
            sep = "\t" if b"\t" in first else None
            df = pd.read_csv(io.BytesIO(raw), sep=sep, engine="python", skiprows=skip)  # no comment="#": some headers start with "#ID" (e.g. GSE183439)
            if df.shape[1] > 1 and all(re.fullmatch(r"-?[\d.eE+]+", str(c)) for c in df.columns[1:]) and \
               not re.search(r"(?i)gene|symbol|name|unnamed|feature|probe|transcript|^#?id$|^$", str(df.columns[0])):  # headerless (htseq/STAR): first data row was read as header
                df = pd.read_csv(io.BytesIO(raw), sep=sep, engine="python", skiprows=skip, header=None)
            df.columns = [str(c).lstrip("#") for c in df.columns]
    except Exception: return None
    if sum(str(c).startswith("Unnamed") for c in df.columns) > len(df.columns) / 2:  # header is on a later row (common in Excel exports)
        raw_df = pd.read_excel(io.BytesIO(raw), header=None) if re.search(r"\.xlsx?$", name) else pd.read_csv(io.BytesIO(raw), sep=None, engine="python", header=None)
        h = next((i for i in range(min(20, len(raw_df))) if raw_df.iloc[i].astype(str).str.contains(r"[A-Za-z]").sum() >= 3 and
                  pd.to_numeric(raw_df.iloc[i + 1], errors="coerce").notna().sum() >= 3), None)
        if h is not None:
            names, seen = [], {}
            for x in map(str, raw_df.iloc[h]): names.append(f"{x}.{seen[x]}" if x in seen else x); seen[x] = seen.get(x, 0) + 1  # repeated blocks (FPKM | COUNTS) -> M1, M1.1
            df = raw_df.iloc[h + 1:].set_axis(names, axis=1)
    if isinstance(df.index, pd.RangeIndex):  # else pandas already used the unnamed gene column as index (header one field short)
        ids = [c for c in df.columns if pd.to_numeric(df[c], errors="coerce").notna().mean() < .5]
        df = df.set_index(ids[0] if ids else df.columns[0])  # gene-id column can be last (e.g. GSE283465)
    df = df[~df.index.astype(str).str.match(r"^(N_(unmapped|multimapping|noFeature|ambiguous)|__)")]  # STAR / HTSeq summary rows
    num = df.apply(pd.to_numeric, errors="coerce")
    return num.loc[:, num.notna().mean() > .9]  # keep numeric sample columns; drop annotation columns

COUNT_COLS = {"expected_count", "est_counts", "numreads", "count", "counts", "raw.counts", "rawcount", "matchcounts", "reads", "expression value"}
def sample_col(d):
    """one per-sample table -> (counts Series, sc metrics or None). Column chosen by name; cells-as-columns summed; anything else ambiguous -> None (FAIL)."""
    if d is None or not d.shape[1]: return None, None
    hit = [c for c in d.columns if str(c).lower() in COUNT_COLS]
    if hit: return (d[hit[0]].round() if str(hit[0]).lower() in ("expected_count", "est_counts", "numreads") else d[hit[0]]), None  # RSEM/kallisto/salmon estimated counts -> rounded, as tximport does for DESeq2
    if d.shape[1] == 1: return d.iloc[:, 0], None
    cc = [c for c in d.columns if re.search(r"count", str(c), re.I) and pd.api.types.is_numeric_dtype(d[c])]
    if len(cc) == 1: return d[cc[0]], None  # e.g. 'read_count_Control1' next to an id column
    if d.shape[1] == 3 and list(map(str, d.columns)) == ["1", "2", "3"]:  # STAR ReadsPerGene: unstranded | forward | reverse
        u, f, r = d.sum(); return (d["2"] if f > 3 * r else d["3"] if r > 3 * f else d["1"] if .8 < f / max(r, 1) < 1.25 else None), None
    if d.shape[1] > 20: return sc_counts(sparse.csc_matrix(d.fillna(0).to_numpy()), list(d.index))  # cell-barcode columns -> pseudobulk
    return None, None

def sc_counts(M, genes):
    """genes x cells sparse matrix -> per-gene summed counts + cell metrics."""
    ncnt = np.asarray(M.sum(0)).ravel(); nfeat = np.asarray((M > 0).sum(0)).ravel()
    mt = np.asarray(M[[i for i, g in enumerate(genes) if str(g).lower().startswith("mt-")], :].sum(0)).ravel() / np.maximum(ncnt, 1)
    keep = ncnt > 0
    return pd.Series(np.asarray(M[:, keep].sum(1)).ravel(), index=genes).groupby(level=0).sum(), dict(cells=int(keep.sum()), med_nCount=float(np.median(ncnt[keep])), med_nFeature=float(np.median(nfeat[keep])), med_pct_mt=float(100 * np.median(mt[keep])))

def member_counts(mem):
    """all tar members of ONE sample {name: bytes} -> (counts Series, sc metrics or None)."""
    inner = [k for k in mem if re.search(r"\.(tar\.gz|tgz)$", k)]
    if inner:  # sample packed as its own tar (e.g. GSE332910)
        with tarfile.open(fileobj=io.BytesIO(mem[inner[0]])) as t: mem = {m.name: t.extractfile(m).read() for m in t.getmembers() if m.isfile()}
    if any(re.search(r"\.mtx(\.gz)?$", k) for k in mem): return mtx_counts(mem)  # 10x v3 (gz) and v2 (plain matrix.mtx + genes.tsv)
    h5 = [k for k in mem if k.endswith(".h5")]
    if h5:  # 10x HDF5
        import h5py
        with h5py.File(io.BytesIO(mem[h5[0]]), "r") as f:
            g = f["matrix"]; M = sparse.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:]))
            genes = [x.decode() for x in g["features"]["name"][:]]
        return sc_counts(M, genes)
    gtf = [k for k in mem if re.search(r"\.gtf(\.gz)?$", k)]
    if gtf: return gtf_expr(mem[gtf[0]]), None
    files = [k for k in mem if not k.endswith("/") and mem[k]]
    cm = [k for k in files if re.search(r"counts?\.csv(\.gz)?$", k)]; md = [k for k in files if re.search(r"metadata\.csv(\.gz)?$", k)]
    if len(cm) == 1 and len(md) == 1: return cell_matrix_pseudobulk(mem[cm[0]], mem[md[0]])  # per-sample cell x gene matrix + cell metadata (e.g. GSE225948)
    if len(files) > 1:  # raw counts next to normalised/RPKM/FPKM/TPM versions of the same sample: the raw counts file is the registered input
        raw = [k for k in files if re.search(r"count", k, re.I) and not re.search(r"normali|rpkm|fpkm|tpm|cpm|metadata|barcode|feature", k, re.I)]
        if len(raw) == 1: files = raw
    if len(files) != 1: raise ValueError(f"unrecognised per-sample file set ({len(files)} files: {sorted(files)[:4]}); refusing to guess")
    return sample_col(read_table(files[0], mem[files[0]]))

def cell_matrix_pseudobulk(cnt, meta):
    """Per-sample gene x cell (or cell x gene) CSV of (corrected) counts + per-cell metadata -> pseudobulk gene sums (rounded) + cell metrics.
    Read in row chunks (memory). Orientation is decided by matching the metadata cell ids."""
    raw = gzip.decompress(cnt) if cnt[:2] == b"\x1f\x8b" else cnt; md = pd.read_csv(io.BytesIO(gzip.decompress(meta) if meta[:2] == b"\x1f\x8b" else meta), index_col=0)
    head = pd.read_csv(io.BytesIO(raw), index_col=0, nrows=2); cells_in_cols = len(set(head.columns) & set(md.index)) > 0.5 * len(head.columns)
    tot = None
    for ch in pd.read_csv(io.BytesIO(raw), index_col=0, chunksize=2000):
        if cells_in_cols: tot = pd.concat([tot, ch.sum(1)]) if tot is not None else ch.sum(1)
        else: tot = ch.sum(0) if tot is None else tot.add(ch.sum(0), fill_value=0)
    tot = tot.groupby(level=0).sum().round()
    q = dict(cells=len(md), med_nCount=float(md["nCount_RNA"].median()) if "nCount_RNA" in md else float("nan"),
             med_nFeature=float(md["nFeature_RNA"].median()) if "nFeature_RNA" in md else float("nan"), med_pct_mt=float(md["percent.mt"].median()) if "percent.mt" in md else float("nan"))
    return tot, q

def gtf_expr(raw):
    """StringTie / Cufflinks / ballgown per-sample GTF -> per-gene TPM (FPKM rescaled to sum 1e6 if no TPM); novel transcripts without a gene name dropped."""
    if raw[:2] == b"\x1f\x8b": raw = gzip.decompress(raw)
    v = {}
    for l in raw.decode(errors="replace").splitlines():
        f = l.split("\t")
        if len(f) < 9 or f[2] != "transcript": continue
        a = dict(re.findall(r'(\w+) "([^"]*)"', f[8])); g = a.get("ref_gene_name") or a.get("gene_name") or (a.get("gene_id") if a.get("gene_id", "").startswith("ENS") else None); x = a.get("TPM") or a.get("FPKM")
        if g and x: v[g] = v.get(g, 0.0) + float(x)
    s = pd.Series(v, dtype=float); return s / s.sum() * 1e6 if s.sum() > 0 else None

def mtx_counts(members):
    """10x triplet (matrix.mtx.gz + features/genes + barcodes) of ONE sample -> per-gene summed counts + cell metrics."""
    from scipy.io import mmread
    un = lambda b: gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b
    m = next(v for k, v in members.items() if re.search(r"\.mtx(\.gz)?$", k))
    f = next(v for k, v in members.items() if re.search(r"(features|genes)\.tsv(\.gz)?$", k))
    M = mmread(io.BytesIO(un(m))).tocsc(); genes = [l.split("\t")[1 if "\t" in l else 0] for l in un(f).decode().splitlines()]
    assert M.shape[0] == len(genes), f"matrix rows {M.shape[0]} != genes {len(genes)}"
    return sc_counts(M, genes)

def sm_desc(acc):
    """{gsm: [description..., source_name]} from the series matrix headers."""
    out = {}
    for f in __import__("glob").glob(os.path.join(GEO, acc, "*series_matrix*")):
        hdr = {}
        for line in gzip.open(f, "rt", encoding="utf-8", errors="replace"):
            if line.startswith("!series_matrix_table_begin"): break
            p = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if p[0] in ("!Sample_geo_accession", "!Sample_description", "!Sample_source_name_ch1"): hdr.setdefault(p[0], []).append(p[1:])
        for i, g in enumerate(hdr.get("!Sample_geo_accession", [[]])[0]):
            out.setdefault(g, []).extend(v[i] for k in ("!Sample_description", "!Sample_source_name_ch1") for v in hdr.get(k, []) if i < len(v) and v[i])
    return out

def load_manual(acc, m, gsms):
    """Reviewer mapping {GSM: column} from mapping/*.json (status mapped, confidence high) -> checked DataFrame."""
    if not set(gsms) <= set(m["map"]): return None, "manual map does not cover all arm GSMs", {}
    m = dict(m, map={g: m["map"][g] for g in gsms})
    if len(set(m["map"].values())) != len(gsms): return None, "manual map uses a column twice", {}
    files = m["file"] if isinstance(m["file"], list) else [m["file"]]
    dfs = {f: read_table(f, open(os.path.join(GEO, acc, f), "rb").read()) for f in files if not f.endswith(".tar")}
    tars = [f for f in files if f.endswith(".tar")]
    sc = {}
    def col(v):  # "file::column" when a contrast spans several files; "TAR:member" = one sample's files inside a RAW tar (all members with its GSM prefix)
        if v.startswith("TAR:") and tars:
            pre = v[4:].split("_")[0] + "_"
            with tarfile.open(os.path.join(GEO, acc, tars[0])) as t:
                ms = [x for x in t.getmembers() if x.name.startswith(pre)]
                if v[4:] not in {x.name for x in ms}: return None
                if any(x.size > 1.5e9 for x in ms): raise MemoryError(f"{pre} member >1.5 GB: stream later")
                c, q = member_counts({x.name: t.extractfile(x).read() for x in ms if "ATAC" not in x.name})
            if q: sc[pre[:-1]] = q
            return c
        f, c = v.split("::", 1) if "::" in v else (files[0], v)
        return dfs[f][c] if dfs.get(f) is not None and c in dfs[f].columns else None
    got = {g: col(v) for g, v in m["map"].items()}
    miss = [m["map"][g] for g, c in got.items() if c is None]
    if miss: return None, f"manual map columns not in file or not readable as one count column: {miss[:5]}", {}
    raw = {g: pd.to_numeric(c, errors="coerce") for g, c in got.items()}; lin = max(float(v.max()) for v in raw.values()) > 100
    # same rule as load() (audit 2026-12-01): duplicate ids are summed and missing cells zero-filled only on a linear scale; on a log scale mean and drop.
    # Checked on the PC the same day: none of the 59 analysed manual mappings is a log-scale table with duplicate ids or missing cells, so no result changes.
    X = pd.DataFrame({g: (v.groupby(level=0).sum() if lin else v.groupby(level=0).mean()) for g, v in raw.items()}); X = X.fillna(0) if lin else X.dropna()
    if (X.abs().sum(0) == 0).any(): return None, "a mapped column is empty", {}
    return X[gsms], "", {g: sc[g] for g in gsms if g in sc}

def match_columns(columns, all_gsms, titles, desc):
    """{gsm: column}. Columns are matched against ALL samples of the dataset (not only the arm), so a column of another sample can never be given
    to an arm sample. Pass 1: GSM id in the column name, or exact (normalised) title/description. Pass 2 (only columns and samples still free):
    substring, then whole-word id. A column is used only when exactly one sample matches at the first stage that matches at all."""
    cands = {g: [t for t in ([titles.get(g, "")] + desc.get(g, [])) if norm(t)] for g in all_gsms}; out, used = {}, set()
    stages1 = [lambda c, g: g in str(c), lambda c, g: any(norm(t) == norm(c) for t in cands[g])]
    stages2 = [lambda c, g: any(norm(t) in norm(c) or norm(c) in norm(t) for t in cands[g] if len(norm(t)) > 2),
               lambda c, g: any(norm(c) in {norm(w) for w in re.split(r"[^A-Za-z0-9]+", t)} for t in cands[g])]
    for stages in (stages1, stages2):
        for c in columns:
            if c in used: continue
            free = [g for g in all_gsms if g not in out]
            for st in stages:
                hit = [g for g in free if st(c, g)]
                if hit:
                    if len(hit) == 1: out[hit[0]] = c; used.add(c)
                    break
    return out

def load(acc, files, gsms, titles):
    """-> (DataFrame genes x GSM, note, sc_metrics) ; DataFrame None if columns cannot all be mapped."""
    cols, sc = {}, {}; desc = sm_desc(acc)
    for fn in files:
        p = os.path.join(GEO, acc, fn)
        if not os.path.exists(p): continue
        if fn.endswith(".tar"):
            per = {}
            with tarfile.open(p) as t:
                for m in t.getmembers():
                    g = re.match(r"(GSM\d+)", os.path.basename(m.name))
                    if g and g.group(1) in gsms and m.size > 1.5e9: raise MemoryError(f"{m.name} is {m.size/1e9:.1f} GB: stream later")
                    if g and g.group(1) in gsms: per.setdefault(g.group(1), {})[m.name] = t.extractfile(m).read()
            for g, mem in per.items():
                c, q = member_counts(mem)
                if c is not None: cols[g] = c
                if q: sc[g] = q
        else:
            df = read_table(fn, open(p, "rb").read())
            if df is None: continue
            for g, c in match_columns(list(df.columns), list(titles), titles, desc).items():
                if g in gsms and g not in cols: cols[g] = df[c]
    miss = [g for g in gsms if g not in cols]
    if miss: return None, f"{len(miss)} of {len(gsms)} arm samples not matched to a column: {';'.join(miss[:8])}", sc
    X = pd.DataFrame({g: pd.to_numeric(cols[g], errors="coerce") for g in gsms}) if not any(cols[g].index.duplicated().any() for g in gsms) else None
    if X is None:  # duplicate ids: sum on a linear scale (counts, TPM, FPKM), mean on a log scale
        raw = {g: pd.to_numeric(cols[g], errors="coerce") for g in gsms}; lin = max(float(v.max()) for v in raw.values()) > 100
        X = pd.DataFrame({g: (v.groupby(level=0).sum() if lin else v.groupby(level=0).mean()) for g, v in raw.items()})
    return (X.fillna(0) if float(np.nanmax(X.values)) > 100 else X.dropna()), "", sc  # missing = 0 only on a linear scale

def gate2(acc, cid, s, k, X, sheet, sc):
    counts = (X.values >= 0).all() and np.allclose(X.values, np.round(X.values)) and X.values.max() > 100
    lib = X.sum(0); genes = (X > 0).sum(0)
    L = np.log2(X / lib * 1e6 + 1) if counts else (np.log2(X.clip(lower=0) + 1) if X.values.max() > 100 else X)
    L = L[(L > 1).mean(1) > .5] if counts else L.dropna()
    out = []; lab = ["stroke"] * len(s) + ["control"] * len(k); g = s + k
    if counts:
        ll = np.log10(lib); d = np.abs(ll - ll.median()); mad = 1.4826 * np.median(d) or 1e-9
        out.append(("library_size", "flag" if (d > 3 * mad).any() else "pass", ";".join(lib.index[d > 3 * mad])))
    V = L.loc[L.var(1).sort_values().index[-1000:]].values; V = V - V.mean(1, keepdims=True)
    u, sv, vt = np.linalg.svd(V, full_matrices=False); pcs = vt[:2].T * sv[:2]; z = (pcs - pcs.mean(0)) / (pcs.std(0, ddof=1) + 1e-12)
    rm = [g[i] for i in np.where((np.abs(z) > 3).any(1))[0]]; out.append(("pca_outlier_3sd", "REMOVE" if rm else "pass", ";".join(rm)))
    idx = {str(i).lower().split(".")[0]: i for i in L.index}; idxall = {str(i).lower().split(".")[0]: i for i in X.index}
    f = [idxall[x] for x in FEMALE if x in idxall]; m = [idxall[x] for x in MALE if x in idxall]
    sexbad, sexcall = [], {}
    if f and m:
        Lf = np.log2(X.loc[f].sum(0) / lib * 1e6 + 1) if counts else X.loc[f].mean(0); Lm = np.log2(X.loc[m].sum(0) / lib * 1e6 + 1) if counts else X.loc[m].mean(0)
        for gg in g:
            call = "female" if Lf[gg] - Lm[gg] > 1 else "male" if Lm[gg] - Lf[gg] > 1 else "unclear"; sexcall[gg] = call
            lbl = sheet.get(gg, {}).get("sex", "").lower()
            if lbl in ("male", "female") and call != "unclear" and call != lbl: sexbad.append(gg)
        out.append(("sex_genes", "REMOVE" if sexbad else "pass", ";".join(sexbad)))
    else: out.append(("sex_genes", "n/a", "no Xist/Y-gene rows in this file"))
    if sc: out.append(("single_cell", "pass", "; ".join(f"{gg}: {v['cells']} cells, nCount {v['med_nCount']:.0f}, nFeature {v['med_nFeature']:.0f}, mt {v['med_pct_mt']:.1f}%" for gg, v in sc.items())[:900]))
    R = np.corrcoef(L.values.T); var = sv**2 / (sv**2).sum()
    fig, ax = plt.subplots(1, 4, figsize=(7.2, 2.1), gridspec_kw=dict(width_ratios=[1.3, 1, 1, 0.9])); fig.subplots_adjust(top=.78, wspace=.55)
    ax[0].bar(range(len(g)), (lib / 1e6) if counts else L.median(0), color=[COL[l] for l in lab]); ax[0].set(xticks=[], ylabel="library size (M)" if counts else "median log2", title="a  " + ("library size" if counts else "level"))
    im = ax[1].imshow(R, cmap="viridis"); ax[1].set(xticks=[], yticks=[], title="b  correlation"); cb = plt.colorbar(im, ax=ax[1], fraction=.046, pad=.03); cb.ax.tick_params(labelsize=5)
    for l in COL: mm = np.array(lab) == l; ax[2].scatter(pcs[mm, 0], pcs[mm, 1], s=10, c=COL[l], label=l, lw=0)
    ax[2].set(xlabel=f"PC1 {var[0]:.0%}", ylabel=f"PC2 {var[1]:.0%}", title="c  PCA"); ax[2].legend(loc="best", handletextpad=.2)
    if f and m:
        for l in COL: mm = np.array(lab) == l; ax[3].scatter(np.array(Lf)[mm], np.array(Lm)[mm], s=10, c=COL[l], lw=0)
        ax[3].set(xlabel="Xist", ylabel="Y genes", title="d  sex check")
    else: ax[3].axis("off"); ax[3].text(0, .5, "d  sex genes\nnot in file", fontsize=6)
    fig.suptitle(f"{cid}  ({len(s)} stroke vs {len(k)} control)", fontsize=7, x=.01, y=.99, ha="left", weight="bold"); os.makedirs(os.path.join(QC, acc), exist_ok=True)
    fig.savefig(os.path.join(QC, acc, f"{cid}_qc_panel.pdf")); fig.savefig(os.path.join(QC, acc, f"{cid}_qc_panel.png"), dpi=200); plt.close(fig)
    rmall = set(rm) | set(sexbad); left = (len([x for x in s if x not in rmall]), len([x for x in k if x not in rmall]))
    out.append(("n_after_removal", "pass" if min(left) >= 2 else "DROP", f"{left[0]} vs {left[1]}")); return out

def main():
    logp = os.path.join(QC, "QC_LOG.csv"); log = list(csv.DictReader(open(logp, encoding="utf-8")))
    todo = {r["contrast"] for r in log if r["check"] != "review_exclusion" and (r["check"] == "expression_qc" and r["result"] == "pending") or (r["check"] in ("columns_to_gsm", "stage2_error") and r["result"] == "FAIL")}
    aset = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(META, "ANALYSIS_SET.csv"), encoding="utf-8"))}
    gs = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(META, "contrasts_by_phase_gsms.csv"), encoding="utf-8"))}
    import glob, json
    MANUAL = {k: v for f in sorted(glob.glob(os.path.join(ROOT, "mapping", "mapping_*.json"))) for k, v in json.load(open(f, encoding="utf-8")).items()
              if v.get("status") == "mapped" and v.get("confidence") == "high"}
    print("manual mappings (high):", len(MANUAL), flush=True)
    globals()["MANUAL"] = MANUAL
    OVR = json.load(open(os.path.join(ROOT, "mapping", "verified_overrides.json"), encoding="utf-8")) if os.path.exists(os.path.join(ROOT, "mapping", "verified_overrides.json")) else {"exclude": {}, "arms": {}}
    new = []
    for cid in sorted(todo):
        acc = aset[cid]["accession"]; s, k = gs[cid]["stroke_gsms"].split(";"), gs[cid]["control_gsms"].split(";")
        if cid in OVR["exclude"]:
            new.append(dict(dataset=acc, contrast=cid, gate="gate2", check="review_exclusion", result="DROP", detail=OVR["exclude"][cid])); print(cid, "EXCLUDED", flush=True); continue
        if cid in OVR["arms"]: s, k = OVR["arms"][cid]["stroke"], OVR["arms"][cid]["control"]
        sheet = {r["gsm"]: r for r in csv.DictReader(open(os.path.join(META, "sample_sheets", f"{acc}.tsv"), encoding="utf-8"), delimiter="\t")}
        try:
            if cid in MANUAL: X, why, sc = load_manual(acc, MANUAL[cid], s + k); why = why and f"manual: {why}"
            else: X, why, sc = load(acc, [f for f in aset[cid]["data_files"].split(";") if "series_matrix" not in f], s + k, {g: v["title"] for g, v in sheet.items()})
            rows = [("columns_to_gsm", "FAIL", why)] if X is None else [("columns_to_gsm", "pass", f"{X.shape[0]} genes")] + gate2(acc, cid, s, k, X, sheet, sc)
        except Exception as e: rows = [("stage2_error", "FAIL", f"{type(e).__name__}: {str(e)[:200]}")]
        new += [dict(dataset=acc, contrast=cid, gate="gate2", check=c, result=r, detail=d) for c, r, d in rows]
        print(cid, [r[1] for r in rows], flush=True)
    log = [r for r in log if not (r["contrast"] in todo and r["gate"] == "gate2")] + new
    with open(logp, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, ["dataset", "contrast", "gate", "check", "result", "detail"]); w.writeheader(); w.writerows(log)
    res = {}
    for r in new: res.setdefault(r["contrast"], set()).add(r["result"])
    print("STAGE2", {"contrasts": len(res), "mapped+checked": sum("FAIL" not in v for v in res.values()), "FAIL (mapping/error)": sum("FAIL" in v for v in res.values()),
                     "DROP": sum("DROP" in v for v in res.values()), "with removals": sum("REMOVE" in v for v in res.values())})

if __name__ == "__main__": main()
