#!/usr/bin/env python3
"""Paper 1 QC (registered rules OSF kmj4n; spec pipeline/QC-AND-FIGURES.md). Runs on the PC:
   python qc_p1.py <root=research-data>   (reads root/meta, root/P1-GEO; writes root/qc)
Gate 1 (all contrasts): arm GSMs exist in the GEO series matrix, titles match our sheet, labelled sex agrees, >=2 per arm.
Gate 2 (array datasets whose analysis file is the series matrix): intensity distribution, correlation, PCA outliers (>3 SD on PC1/PC2,
registered), sex genes (needs probe annotation -> 'pending' until GPL files are added). Other file types: Gate 2 = 'pending (stage 2)'."""
import csv, gzip, glob, os, re, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = sys.argv[1] if len(sys.argv) > 1 else r"research-data"; META, GEO, QC = (os.path.join(ROOT, d) for d in ("meta", "P1-GEO", "qc"))
plt.style.use(os.path.join(META, "nature.mplstyle")); COL = {"stroke": "#D55E00", "control": "#0072B2"}

def series_matrix(acc):
    """-> {gsm: {'title', 'chars'}} and expression {gsm: np.array} (+ row ids) merged over all platform files of the accession."""
    meta, expr, ids = {}, {}, None
    for f in sorted(glob.glob(os.path.join(GEO, acc, "*series_matrix*"))):
        hdr, tab, intab = {}, [], False
        for line in gzip.open(f, "rt", encoding="utf-8", errors="replace"):
            if line.startswith("!series_matrix_table_begin"): intab = True; continue
            if line.startswith("!series_matrix_table_end"): break
            p = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if intab: tab.append(p)
            elif p[0] in ("!Sample_geo_accession", "!Sample_title", "!Sample_characteristics_ch1"): hdr.setdefault(p[0], []).append(p[1:])
        g = hdr.get("!Sample_geo_accession", [[]])[0]
        for i, gsm in enumerate(g):
            meta[gsm] = dict(title=hdr["!Sample_title"][0][i], chars=" | ".join(c[i] for c in hdr.get("!Sample_characteristics_ch1", []) if i < len(c)))
        if len(tab) > 1:
            cols = tab[0][1:]; rows = [r for r in tab[1:] if len(r) == len(cols) + 1]
            if rows:
                ids = [r[0] for r in rows]
                M = np.array([[float(v) if v not in ("", "null", "NA") else np.nan for v in r[1:]] for r in rows])
                expr.update({c: (ids, M[:, j]) for j, c in enumerate(cols)})  # keep probe ids: platforms differ
    return meta, expr, ids

def sex_of(t):
    m = re.search(r"(?:sex|gender)\s*:\s*(\w+)", t.lower())
    return {"m": "male", "male": "male", "man": "male", "f": "female", "female": "female", "woman": "female"}.get(m.group(1) if m else "", "")

def gate1(c, sheet, meta):
    s, k = [x for x in c["stroke_gsms"].split(";") if x], [x for x in c["control_gsms"].split(";") if x]; out = []
    if not s and not k: return [("arm_gsms", "MANUAL", "hand-defined contrast: GSM lists to be set by hand")], s, k
    base = lambda g: g.split("|")[0]  # sub-sample units 'GSM|Mouse-id' (hashtagged single-cell) are checked through their GSM
    miss = [g for g in s + k if base(g) not in meta]
    out.append(("gsm_in_geo", "FAIL" if miss else "pass", f"missing {';'.join(miss)}" if miss else ""))
    bad = [g for g in s + k if base(g) in meta and base(g) in sheet and sheet[base(g)]["title"].strip() != meta[base(g)]["title"].strip()]
    out.append(("title_match", "FAIL" if bad else "pass", ";".join(bad)))
    sx = [g for g in s + k if base(g) in meta and base(g) in sheet and sheet[base(g)]["sex"].lower() in ("male", "female") and sex_of(meta[base(g)]["chars"]) and sex_of(meta[base(g)]["chars"]) != sheet[base(g)]["sex"].lower()]
    out.append(("sex_label", "FAIL" if sx else "pass", ";".join(sx)))
    out.append(("n_per_arm", "pass" if len(s) >= 2 and len(k) >= 2 else "FAIL", f"{len(s)} vs {len(k)}"))
    return out, s, k

def gate2_array(acc, cid, s, k, expr):
    g = [x for x in s + k if x in expr]
    if len(g) < len(s + k): return [("expr_columns", "FAIL", "arm GSM without values")], []
    common = set.intersection(*(set(expr[x][0]) for x in g))  # probes shared by every arm sample (multi-platform series)
    if len(common) < 1000: return [("expr_columns", "FAIL", f"arm samples span platforms with {len(common)} shared probes")], []
    order = sorted(common); pos = {}
    def take(ids, v):  # same probe order for every sample, whatever its platform's row order
        d = pos.setdefault(id(ids), {pid: i for i, pid in enumerate(ids)}); return v[[d[q] for q in order]]
    X = np.column_stack([take(*expr[x]) for x in g]); X = X[np.isfinite(X).all(1)]
    if X.shape[0] < 1000: return [("expr_values", "pending", f"series matrix has only {X.shape[0]} complete probes; use supplementary files (stage 2)")], []
    qx = np.nanquantile(X, [0, .25, .5, .75, .99, 1.0])
    if (qx[4] > 100) or (qx[5] - qx[0] > 50 and qx[1] > 0) or (qx[1] > 0 and qx[1] < 1 and qx[3] > 1 and qx[3] < 2): X = np.log2(np.where(X > 0, X, np.nan)); X = X[np.isfinite(X).all(1)]  # full GEO2R auto-log rule and transform (rows with values <= 0 dropped)
    lab = ["stroke"] * len(s) + ["control"] * len(k)
    spread = float(np.ptp(np.median(X, 0)))  # mixed normalisations show as a jump in sample medians (seen in GSE196266)
    sc = ("scale_consistency", "pass", f"medians within {spread:.1f} log2")
    if spread > 1.0:  # per-submission normalisation: joint quantile normalisation, exactly as in the DE step (limma normalizeBetweenArrays)
        X = np.sort(X, 0).mean(1)[np.argsort(np.argsort(X, 0, kind="stable"), 0)]
        sc = ("scale_consistency", "pass", f"raw sample medians differed by {spread:.1f} log2; QC and DE on jointly quantile-normalised values")
    med = np.median(X, 0); mad = np.median(np.abs(med - np.median(med))) or 1e-9
    off = [g[i] for i in np.where(np.abs(med - np.median(med)) > 3 * 1.4826 * mad)[0]]
    V = X[np.argsort(X.var(1))[-1000:]]; V = V - V.mean(1, keepdims=True)
    u, sv, vt = np.linalg.svd(V, full_matrices=False); pcs = (vt[:2].T * sv[:2]); z = (pcs - pcs.mean(0)) / (pcs.std(0, ddof=1) + 1e-12)
    out_pca = [g[i] for i in np.where((np.abs(z) > 3).any(1))[0]]; var = sv**2 / (sv**2).sum()
    R = np.corrcoef(X.T)
    fig, ax = plt.subplots(1, 4, figsize=(7.2, 2.1), gridspec_kw=dict(width_ratios=[1.3, 1, 1, 0.7])); fig.subplots_adjust(top=.78, wspace=.55)
    bp = ax[0].boxplot(X, showfliers=False, patch_artist=True, widths=.6)
    for b, l in zip(bp["boxes"], lab): b.set(facecolor=COL[l], alpha=.6, lw=.4)
    ax[0].set(xticks=[], ylabel="log2 intensity", title="a  intensity"); im = ax[1].imshow(R, cmap="viridis"); ax[1].set(xticks=[], yticks=[], title="b  correlation")
    cb = plt.colorbar(im, ax=ax[1], fraction=.046, pad=.03); cb.ax.tick_params(labelsize=5)
    for l in COL: m = np.array(lab) == l; ax[2].scatter(pcs[m, 0], pcs[m, 1], s=10, c=COL[l], label=l, lw=0)
    ax[2].set(xlabel=f"PC1 {var[0]:.0%}", ylabel=f"PC2 {var[1]:.0%}", title="c  PCA"); ax[2].legend(loc="best", handletextpad=.2)
    ax[3].axis("off"); ax[3].text(0, .5, "d  sex check\npending:\nprobe annotation\n(GPL) needed", fontsize=6, va="center")
    fig.suptitle(f"{cid}  ({len(s)} stroke vs {len(k)} control)", fontsize=7, x=.01, y=.99, ha="left", weight="bold"); os.makedirs(os.path.join(QC, acc), exist_ok=True)
    fig.savefig(os.path.join(QC, acc, f"{cid}_qc_panel.pdf")); fig.savefig(os.path.join(QC, acc, f"{cid}_qc_panel.png"), dpi=200); plt.close(fig)
    return [sc, ("intensity_outlier", "flag" if off else "pass", ";".join(off)), ("pca_outlier_3sd", "REMOVE" if out_pca else "pass", ";".join(out_pca)),
            ("sex_genes", "pending", "needs GPL probe annotation")], out_pca

def main():
    aset = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(META, "ANALYSIS_SET.csv"), encoding="utf-8"))}
    gs = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(META, "contrasts_by_phase_gsms.csv"), encoding="utf-8")) if r["contrast_id"] in aset}
    assert len(gs) == len(aset), f"GSM lists for {len(gs)} of {len(aset)} contrasts"
    os.makedirs(QC, exist_ok=True); log = []
    for acc in sorted({c["accession"] for c in gs.values()}):
        sheet = {r["gsm"]: r for r in csv.DictReader(open(os.path.join(META, "sample_sheets", f"{acc}.tsv"), encoding="utf-8"), delimiter="\t")}
        meta, expr, _ = series_matrix(acc)
        if not meta:  # no series matrix (old series): GSM ids from RAW tar member names; titles/sex not checkable here
            import tarfile
            for t in glob.glob(os.path.join(GEO, acc, "*RAW.tar")):
                meta.update({g: dict(title=sheet.get(g, {}).get("title", ""), chars="") for m in tarfile.open(t).getnames() for g in re.findall(r"GSM\d+", m)})
        for cid, c in sorted((k, v) for k, v in gs.items() if v["accession"] == acc):
            g1, s, k = gate1(c, sheet, meta); rows = [("gate1",) + x for x in g1]
            if all(r[1] == "pass" for r in g1):
                if aset[cid]["files_note"] == "series matrix" and expr:
                    g2, rm = gate2_array(acc, cid, s, k, expr); rows += [("gate2",) + x for x in g2]
                    if any(x[1] in ("pending", "FAIL") for x in g2): log += [dict(dataset=acc, contrast=cid, gate=a, check=b, result=r, detail=d) for a, b, r, d in rows]; continue
                    left = (len([x for x in s if x not in rm]), len([x for x in k if x not in rm]))
                    rows.append(("gate2", "n_after_removal", "pass" if min(left) >= 2 else "DROP", f"{left[0]} vs {left[1]}"))
                else: rows.append(("gate2", "expression_qc", "pending", f"stage 2: {aset[cid]['files_note']}"))
            log += [dict(dataset=acc, contrast=cid, gate=a, check=b, result=r, detail=d) for a, b, r, d in rows]
    with open(os.path.join(QC, "QC_LOG.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, ["dataset", "contrast", "gate", "check", "result", "detail"]); w.writeheader(); w.writerows(log)
    per = {}
    for r in log: per.setdefault(r["contrast"], set()).add(r["result"])
    summ = {"gate1 FAIL": sum("FAIL" in v for v in per.values()), "gate2 DROP": sum("DROP" in v for v in per.values()),
            "pass so far": sum(not ({"FAIL", "DROP"} & v) for v in per.values()), "gate2 pending": sum("pending" in v for v in per.values()), "contrasts": len(per)}
    print(summ)

if __name__ == "__main__": main()
