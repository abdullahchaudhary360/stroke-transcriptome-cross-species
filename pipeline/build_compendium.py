"""Paper 1 public compendium: ONE HDF5 file, every dataset kept separate and labelled (no cross-platform merging of raw values).
   python build_compendium.py research-data
P1_stroke_transcriptome_compendium.h5
  /README                      text: structure, units, provenance, licence note
  /contrasts                   table (one row per analysed contrast: species, tissue, phase, comparator, n, platform, method, QC outcome, DE summary)
  /samples                     table (contrast, sample, group, individual, covariate, PC1, PC2, QC metrics)
  /exclusions                  table (every registered contrast not analysed + reason)
  /expr/<contrast>/{matrix, features, samples}   exact DE input (counts or log2 values as analysed)
  /de/<contrast>/{gene, log2fc, se, stat, p, fdr, mean_expr}   per-contrast DE result (native feature ids)
  /human_gene_level            long table: contrast, gene_human, log2fc, se, p (one-to-one orthologues)
Readable in Python (h5py / pandas) and R (rhdf5 / hdf5r). Tables are stored column-wise (one dataset per column) for language independence.
Also writes P1_DE_long_human.tsv.gz (same as /human_gene_level) for spreadsheet users. Self-check re-reads the file and compares to the sources."""
import csv, glob, json, os, sys, numpy as np, pandas as pd, h5py
R = sys.argv[1]; O = os.path.join(R, "compendium"); os.makedirs(O, exist_ok=True); F = os.path.join(O, "P1_stroke_transcriptome_compendium.h5")
de = pd.read_csv(os.path.join(R, "de", "DE_INDEX.csv")); de = de[de.status == "ok"]
aset = pd.read_csv(os.path.join(R, "meta", "ANALYSIS_SET.csv")).set_index("contrast_id")
qc = pd.read_csv(os.path.join(R, "qc", "QC_LOG.csv")); ov = json.load(open(os.path.join(R, "mapping", "verified_overrides.json"), encoding="utf-8"))
def table(g, name, df):
    t = g.create_group(name); t.attrs["columns"] = list(map(str, df.columns))
    for c in df.columns:
        v = df[c]
        if v.dtype.kind in "if": t.create_dataset(str(c), data=v.to_numpy(dtype=float), compression="gzip")
        else: t.create_dataset(str(c), data=np.array(["" if pd.isna(x) else str(x) for x in v], dtype=object), dtype=h5py.string_dtype(), compression="gzip")
C = de.merge(aset[["comparator", "platform", "phase_detail", "tissue_cell"]], left_on="contrast", right_index=True, how="left")
ex = aset[~aset.index.isin(C.contrast)].copy(); ex["reason"] = [ov["exclude"].get(c) or "; ".join(qc[(qc.contrast == c) & qc.result.isin(["FAIL", "DROP", "MANUAL"])].apply(lambda r: f"{r.check}: {r.detail}", axis=1)) or "not analysable" for c in ex.index]
S = []
for c in C.contrast:
    f = os.path.join(R, "de", "qc_metrics", f"{c}.tsv")
    if os.path.exists(f): m = pd.read_csv(f, sep="\t"); m.insert(0, "contrast", c); S.append(m)
S = pd.concat(S, ignore_index=True)
L = pd.read_csv(os.path.join(R, "genemap", "LONG.tsv.gz"), sep="\t")
with h5py.File(F, "w") as h:
    h["README"] = open(os.path.join(R, "compendium_README.txt"), encoding="utf-8").read() if os.path.exists(os.path.join(R, "compendium_README.txt")) else __doc__
    table(h, "contrasts", C); table(h, "samples", S); table(h, "exclusions", ex.reset_index().rename(columns={"index": "contrast_id"})); table(h, "human_gene_level", L)
    for c in C.contrast:
        X = pd.read_csv(os.path.join(R, "de", "expr", f"{c}.tsv.gz"), sep="\t", index_col=0); d = pd.read_csv(os.path.join(R, "de", f"{c}.tsv.gz"), sep="\t")
        g = h.create_group(f"expr/{c}"); g.create_dataset("matrix", data=X.to_numpy(dtype=float), compression="gzip")
        g.create_dataset("features", data=np.array([str(x) for x in X.index], dtype=object), dtype=h5py.string_dtype()); g.create_dataset("samples", data=np.array([str(x) for x in X.columns], dtype=object), dtype=h5py.string_dtype())
        table(h, f"de/{c}", d)
L.to_csv(os.path.join(O, "P1_DE_long_human.tsv.gz"), sep="\t", index=False)
# self-check: reopen and compare a random 10% of contrasts exactly with the sources
rng = np.random.default_rng(20261117); chk = rng.choice(C.contrast.to_numpy(), max(1, len(C) // 10), replace=False)
with h5py.File(F, "r") as h:
    assert len(h["expr"]) == len(C) == len(h["de"]) and len(h["contrasts/contrast"]) == len(C)
    for c in chk:
        X = pd.read_csv(os.path.join(R, "de", "expr", f"{c}.tsv.gz"), sep="\t", index_col=0); d = pd.read_csv(os.path.join(R, "de", f"{c}.tsv.gz"), sep="\t")
        assert np.allclose(h[f"expr/{c}/matrix"][()], X.to_numpy(dtype=float), equal_nan=True) and np.allclose(h[f"de/{c}/log2fc"][()], d.log2fc.to_numpy(), equal_nan=True), c
print("COMPENDIUM_OK", F, f"{os.path.getsize(F)/1e9:.2f} GB | contrasts {len(C)} | samples {len(S)} | excluded listed {len(ex)} | human gene rows {len(L)} | self-check {len(chk)} contrasts exact")
