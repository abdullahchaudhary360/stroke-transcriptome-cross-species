"""Gate 3 value and per-sample quality values for every analysed comparison of E_final, from the matrices used for DE (same functions as before).
   python code/qc_fill.py E_final   -> qc/GATE3.csv (all), de/qc_metrics/<contrast>.tsv (missing ones, and those whose sample set changed)"""
import os, sys, shutil, numpy as np, pandas as pd
R = os.path.abspath(sys.argv[1]); sys.argv = ["de_p1.py", R]; sys.path.insert(0, R); import de_p1 as DE
DE.OUT = os.path.join(R, "de"); RATIO = {"GSE23160_p1", "GSE23160_p2", "GSE35589_p1", "GSE38037_p1"}
D = pd.read_csv(R + "/de/DE_INDEX.csv"); D = D[D.status == "ok"]; old = pd.read_csv(R + "/qc/GATE3.csv").set_index("contrast"); out = []; redo = []; nog = []
G = pd.read_csv(R + "/meta/contrasts_by_phase_gsms.csv").set_index("contrast_id"); import json; OV = json.load(open(R + "/mapping/verified_overrides.json")).get("arms", {})
for r in D.itertuples():
    X = pd.read_csv(f"{R}/de/expr/{r.contrast}.tsv.gz", sep="\t", index_col=0).astype(float); cnt = str(r.method).startswith("DESeq2"); L = np.log2(X / X.sum() * 1e6 + 1) if cnt else X
    Y = L[(X > 0).all(axis=1) & np.isfinite(X).all(axis=1)]; c = np.corrcoef(Y.values.T); med = float(np.median(c[np.triu_indices_from(c, 1)])) if len(Y) > 100 else np.nan
    out.append(dict(contrast=r.contrast, species=r.species, method=str(r.method)[:40], genes_all_detected=len(Y), median_pairwise_r=round(med, 3), gate3="n/a (ratio data)" if r.contrast in RATIO else ("pass" if med >= .5 else "FAIL")))
    p = f"{R}/de/qc_metrics/{r.contrast}.tsv"; have = set(pd.read_csv(p, sep="\t")["sample"].astype(str)) if os.path.exists(p) else set()
    if have != set(map(str, X.columns)):
        arm = OV.get(r.contrast) or ({"stroke": G.loc[r.contrast, "stroke_gsms"].split(";"), "control": G.loc[r.contrast, "control_gsms"].split(";")} if r.contrast in G.index and isinstance(G.loc[r.contrast, "stroke_gsms"], str) and isinstance(G.loc[r.contrast, "control_gsms"], str) else None); g = {}
        if arm: g = {s: k for k in ("stroke", "control") for s in arm[k] if s in X.columns}
        if len(g) != X.shape[1]: nog.append((r.contrast, X.shape[1], len(g), list(X.columns)[:3])); continue
        DE.qc_metrics(r.contrast, X, pd.Series(g).reindex(X.columns), cnt, str(r.method).startswith("limma (array")); redo.append(r.contrast)
N = pd.DataFrame(out); j = N.set_index("contrast").join(old[["median_pairwise_r"]], rsuffix="_old").dropna(); d = (j.median_pairwise_r - j.median_pairwise_r_old).abs()
print(len(N), N.gate3.value_counts().to_dict(), "| unchanged", int((d < .002).sum()), "changed", j[d >= .002][["median_pairwise_r_old", "median_pairwise_r"]].to_dict("index")); print("lowest", N.nsmallest(5, "median_pairwise_r")[["contrast", "median_pairwise_r", "gate3"]].values.tolist())
shutil.copy(R + "/qc/GATE3.csv", R + "/qc/GATE3_before_fill.csv"); N.to_csv(R + "/qc/GATE3.csv", index=False); print("qc_metrics written", len(redo), redo); print("group labels not found", nog)
