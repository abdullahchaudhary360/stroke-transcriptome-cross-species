"""Recompute per-sample QC metrics for every analysed contrast from the saved DE inputs (de/expr) with the current qc_metrics rule.
   python qc_recompute.py research-data"""
import os, sys, csv, numpy as np, pandas as pd
R = sys.argv[1]; src = open(os.path.join(R, "de_p1.py"), encoding="utf-8").read()
ns = {"np": np, "pd": pd, "os": os, "OUT": os.path.join(R, "de")}; exec(src[src.index("def qc_metrics("):src.index("\ndef main():")], ns)
n = 0
for r in csv.DictReader(open(os.path.join(R, "de", "DE_INDEX.csv"), encoding="utf-8")):
    if r["status"] != "ok": continue
    X = pd.read_csv(os.path.join(R, "de", "expr", f"{r['contrast']}.tsv.gz"), sep="\t", index_col=0)
    ns_s, ns_k = int(r["n_stroke"]), int(r["n_control"]); groups = pd.Series(["stroke"] * ns_s + ["control"] * ns_k, index=X.columns)
    ns["qc_metrics"](r["contrast"], X, groups, r["method"].startswith("DESeq2"), r["method"].startswith("limma (array")); n += 1
print("QC_RECOMPUTE_DONE", n)
