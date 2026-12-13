import sys, os, numpy as np, pandas as pd
sys.path.insert(0, sys.argv[1]); import p1_meta as M
L = pd.read_csv(os.path.join(sys.argv[1], "genemap", "LONG.tsv.gz"), sep="\t"); A = pd.read_csv(os.path.join(sys.argv[1], "meta", "ANALYSIS_SET.csv")).set_index("contrast_id")
for sp in ("Homo sapiens", "Rattus norvegicus"):
    d = L[(L.species == sp) & (L.contrast.map(A.tissue_class) == "brain")]; Y = d.pivot(index="gene_human", columns="contrast", values="log2fc").to_numpy(); V = d.pivot(index="gene_human", columns="contrast", values="se").to_numpy() ** 2
    ok = (~np.isnan(Y)).sum(1) >= 2; Y, V = Y[ok], V[ok]  # one-dataset genes have no tau2 (rounding noise only)
    a, b = M._reml_tau2_original(Y, V), M.reml_tau2(Y, V); print(sp, Y.shape, "max |difference| in tau2:", np.abs(a - b).max()); assert np.abs(a - b).max() < 1e-6
