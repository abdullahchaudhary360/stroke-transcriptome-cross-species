# Amendment 3, BOX 4 (3): protein-level descriptive check against PRIDE stroke-brain proteomics.
# Run: uv run --no-project --with pandas --with scipy --with openpyxl python -I pride_protein_concordance.py
# Inputs are untrusted downloads read as data only (pandas/openpyxl), never executed.
import numpy as np, pandas as pd
from scipy.stats import spearmanr, fisher_exact

R = "~/stroke-transcriptome/manuscript/amend3-run/pride"
DL = f"{R}/downloads"
import sys; ROOT_ = sys.argv[1]; P1 = f"{ROOT_}/meta_out"

core = pd.read_csv(f"{P1}/CORE_GENES_brain.csv", usecols=["gene", "direction"]).set_index("gene")["direction"]
core_sign = core.map({"up": 1, "down": -1})
assert core_sign.notna().all()
mouse = pd.read_csv(f"{P1}/pooled/Mus_musculus__brain__all.tsv.gz", sep="\t", usecols=["gene", "log2fc"]).set_index("gene")["log2fc"]


def to_human(sym):
    # shortcut: mouse symbol uppercased = human symbol; no orthologue table exists in p1/genemap (LONG.tsv.gz holds
    # already-mapped expression rows only). Upgrade to an Ensembl/HGNC orthologue table if this result is used beyond description.
    return str(sym).split(";")[0].strip().upper()


def gene_level(df):
    """df: columns gene (mouse symbol), log2fc. Returns human-symbol-level mean log2FC."""
    df = df.dropna(subset=["gene", "log2fc"])
    df = df[np.isfinite(df["log2fc"])]
    df = df.assign(hg=df["gene"].map(to_human))
    df = df[df["hg"].ne("") & df["hg"].ne("NAN")]
    return df.groupby("hg")["log2fc"].mean()


def group_mean_log2(vals, a_cols, b_cols, min_n):
    lv = np.log2(vals.where(vals > 0))
    a, b = lv[a_cols], lv[b_cols]
    ok = (a.notna().sum(axis=1) >= min_n) & (b.notna().sum(axis=1) >= min_n)
    return (a.mean(axis=1) - b.mean(axis=1)).where(ok)


# ---- dataset loaders: each returns (protein-level DataFrame[gene, log2fc], note) ----
def pxd033938():
    f = f"{DL}/PMC10879806_supp/mmc1.xlsx"  # Supplemental table S1, sheet Protein_quant (authors' TMT per-sample values)
    d = pd.read_excel(f, sheet_name="Protein_quant")
    ir = ["11.5R24-1", "11.5R24-2", "11.5R24-3"]; sh = ["Sham-1", "Sham-2", "Sham-3"]
    lfc = group_mean_log2(d[ir + sh].apply(pd.to_numeric, errors="coerce"), ir, sh, 2)
    chk = np.log2(pd.to_numeric(d["11.5R24/Sham Ratio"], errors="coerce"))
    r = spearmanr(lfc, chk, nan_policy="omit")[0]
    return pd.DataFrame({"gene": d["Gene name"], "log2fc": lfc}), f"group means of log2 TMT values (IR 3 vs sham 3, column labels from authors); rho vs authors' log2 ratio = {r:.3f}"


def pxd027145():
    f = f"{DL}/PMC9043414_supp/mmc3.xlsx"  # Supplemental Table S2, all quantified proteins with M2h/Sham ratio
    d = pd.read_excel(f, sheet_name="M2h vs Sham_Qall_protein_list")
    lfc = np.log2(pd.to_numeric(d["M2h/Sham Ratio"], errors="coerce"))
    return pd.DataFrame({"gene": d["Gene name"], "log2fc": lfc}), "log2 of authors' M2h/Sham TMT ratio (per-channel values not published; channel layout not annotated in PRIDE)"


def pxd067155(tp):
    f = f"{DL}/PMC12796063_supp/10571_2025_1645_MOESM2_ESM.xlsx"  # Supp File 2, Table 4: normalised ipsilateral cortex SWATH areas
    raw = pd.read_excel(f, sheet_name="Table 4 Nor.ipsilat.prot.data", header=None)
    hdr = raw.iloc[3].tolist(); lab = raw.iloc[4].tolist()
    assert hdr[2] == "Sample" and lab[2] == "Label"
    d = raw.iloc[5:].copy(); d.columns = hdr
    d = d[d["Sample"].notna()]
    ctrl = [h for h, l in zip(hdr, lab) if l == "CTRL"]; st = [h for h, l in zip(hdr, lab) if l == tp]
    assert len(ctrl) == 5 and len(st) == 5
    lfc = group_mean_log2(d[ctrl + st].apply(pd.to_numeric, errors="coerce"), st, ctrl, 3)
    m = pd.read_csv(f"{DL}/uniprot_map/entry_gene.tsv", sep="\t").drop_duplicates("entry").set_index("entry")["gene"]
    genes = d["Sample"].map(m)
    note = (f"group means of log2 normalised SWATH area ({tp} n=5 vs naive baseline CTRL n=5, labels from authors' table); "
            f"UniProt entry names mapped to gene symbols via UniProt REST: {genes.notna().sum()}/{len(genes)} mapped")
    return pd.DataFrame({"gene": genes.values, "log2fc": lfc.values}), note


DATASETS = [
    ("PXD033938", "Mus musculus", "ipsilateral hippocampus", "tMCAO 1.5 h + 24 h reperfusion vs sham", "TMT6 (MaxQuant)", "PMC10879806 Table S1", pxd033938),
    ("PXD027145", "Mus musculus", "ipsilateral hippocampus", "permanent MCAO 2 h vs sham", "TMT (MaxQuant)", "PMC9043414 Table S2", pxd027145),
    ("PXD067155", "Mus musculus", "ipsilateral cortex", "tMCAO 30 min, day 1 vs naive baseline (no sham)", "SWATH-DIA (PeakView)", "PMC12796063 Supp File 2 Table 4", lambda: pxd067155("D01")),
    ("PXD067155", "Mus musculus", "ipsilateral cortex", "tMCAO 30 min, day 35 vs naive baseline (no sham)", "SWATH-DIA (PeakView)", "PMC12796063 Supp File 2 Table 4", lambda: pxd067155("D35")),
]


def summarise(g):
    g = g[g.index.isin(mouse.index)]  # need a mouse mRNA value for the Spearman and for background sign
    g = g[g != 0]  # zero change has no sign
    is_core = g.index.isin(core_sign.index)
    c, b = g[is_core], g[~is_core]
    c_agree = (np.sign(c) == core_sign[c.index]).sum()
    b_agree = (np.sign(b) == np.sign(mouse[b.index])).sum()
    c_agree_m = (np.sign(c) == np.sign(mouse[c.index])).sum()
    up = core_sign[c.index] == 1
    odds, p = fisher_exact([[c_agree, len(c) - c_agree], [b_agree, len(b) - b_agree]])
    rc = spearmanr(c, mouse[c.index]); rb = spearmanr(b, mouse[b.index])
    return dict(
        n_genes_with_mouse_mrna=len(g), n_core=len(c), n_background=len(b),
        core_agree_core_direction=int(c_agree), core_share=round(c_agree / len(c), 4),
        core_up_n=int(up.sum()), core_up_agree=int((np.sign(c[up]) == 1).sum()),
        core_down_n=int((~up).sum()), core_down_agree=int((np.sign(c[~up]) == -1).sum()),
        background_agree_mouse_mrna_sign=int(b_agree), background_share=round(b_agree / len(b), 4),
        fisher_odds_ratio=round(odds, 3), fisher_p=float(f"{p:.3g}"),
        core_share_vs_mouse_mrna_sign=round(c_agree_m / len(c), 4),
        spearman_core=round(rc[0], 4), spearman_core_p=float(f"{rc[1]:.3g}"),
        spearman_background=round(rb[0], 4), spearman_background_p=float(f"{rb[1]:.3g}"),
    )


rows = []
for acc, sp, tissue, contrast, method, source, fn in DATASETS:
    prot, note = fn()
    g = gene_level(prot)
    row = dict(accession=acc, species=sp, tissue=tissue, contrast=contrast, quant=method, table_source=source,
               n_proteins_rows=int(prot["log2fc"].notna().sum()), n_genes_quantified=len(g))
    row.update(summarise(g)); row["log2fc_method"] = note
    rows.append(row)
    print(acc, contrast, {k: row[k] for k in ["n_core", "core_share", "n_background", "background_share", "fisher_p", "spearman_core", "spearman_background"]})

pd.DataFrame(rows).to_csv(f"{ROOT_}/explore6/PRIDE_RESULTS.csv", index=False)

# self-check: core and mouse inputs are as described
assert len(core) > 2000, len(core)
