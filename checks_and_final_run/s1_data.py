"""figures/fig1_contrasts.tsv and fig1_species.tsv for Figure S1 from the final set (229 analysed + the comparisons of flow/S12_removed_final.csv)."""
import sys, pandas as pd
R = sys.argv[1]; D = pd.read_csv(R + "/de/DE_INDEX.csv"); D = D[D.status == "ok"]; A = pd.read_csv(R + "/meta/ANALYSIS_SET.csv").drop_duplicates("contrast_id").set_index("contrast_id"); X = pd.read_csv(R + "/flow/S12_removed_final.csv").drop_duplicates("contrast")
print(X.columns.tolist(), len(X), "overlap with analysed:", sorted(set(X.contrast) & set(D.contrast))); X = X[~X.contrast.isin(D.contrast)]
pf = lambda c: A.platform.get(c, "")
a = pd.DataFrame(dict(contrast=D.contrast, accession=D.accession, species=D.species, tissue=D.tissue, phase=D.phase, platform=D.contrast.map(pf), n_stroke=D.n_stroke, n_control=D.n_control, status="analysed", reason="", method=D.method))
x = pd.DataFrame(dict(contrast=X.contrast, accession=X.contrast.str.split("_").str[0], species=X.get("species", "Mus musculus"), tissue="brain", phase="", platform="", n_stroke=0, n_control=0, status="excluded", reason="review_exclusion", method=""))
o = pd.concat([a, x]); o.to_csv(R + "/figures/fig1_contrasts.tsv", sep="\t", index=False); print(o.status.value_counts().to_dict())
s = a.groupby("species").agg(datasets=("accession", "nunique"), contrasts=("contrast", "size"), brain=("tissue", lambda t: (t != "blood").sum()), blood=("tissue", lambda t: (t == "blood").sum())).reset_index(); s["other"] = 0; s["unique_samples"] = 0; s.to_csv(R + "/figures/fig1_species.tsv", sep="\t", index=False); print(s.to_string())
