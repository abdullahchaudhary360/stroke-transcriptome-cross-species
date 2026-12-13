"""QC Gate 3 (data quality, 2026-11-17, applied to every analysed contrast with one fixed rule):
median pairwise Pearson r between samples, on genes detected (> 0, finite) in all samples, on the analysis scale (log2 CPM+1 for counts; log values otherwise).
FAIL if < 0.5. Not applicable to ratio-type arrays (values relative to a reference or to the gene median: GSE23160, GSE35589, GSE38037), where between-sample correlation is not meaningful.
   python gate3_quality.py research-data  -> qc/GATE3.csv (+ prints failures)"""
import os, sys, csv, numpy as np, pandas as pd
R = sys.argv[1]; RATIO = {"GSE23160_p1", "GSE23160_p2", "GSE35589_p1", "GSE38037_p1"}; out = []
for r in csv.DictReader(open(os.path.join(R, "de", "DE_INDEX.csv"), encoding="utf-8")):
    if r["status"] != "ok": continue
    X = pd.read_csv(os.path.join(R, "de", "expr", f"{r['contrast']}.tsv.gz"), sep="\t", index_col=0).astype(float)
    if r["method"].startswith("DESeq2"): X = np.log2(X / X.sum() * 1e6 + 1)
    Y = X[(X > 0).all(1) & np.isfinite(X).all(1)]; c = np.corrcoef(Y.values.T); med = float(np.median(c[np.triu_indices_from(c, 1)])) if len(Y) > 100 else float("nan")
    res = "n/a (ratio data)" if r["contrast"] in RATIO else ("FAIL" if not med >= 0.5 else "pass")
    out.append(dict(contrast=r["contrast"], species=r["species"], method=r["method"][:40], genes_all_detected=len(Y), median_pairwise_r=round(med, 3), gate3=res))
pd.DataFrame(out).to_csv(os.path.join(R, "qc", "GATE3.csv"), index=False)
q = os.path.join(R, "qc", "QC_LOG.csv"); L = list(csv.DictReader(open(q, encoding="utf-8"))); have = {(x["contrast"], x["check"]) for x in L}
add = [dict(dataset=o["contrast"].split("_")[0], contrast=o["contrast"], gate="gate3", check="data_quality", result="DROP", detail=f"median pairwise r {o['median_pairwise_r']} < 0.5 ({o['genes_all_detected']} genes detected in all samples)")
       for o in out if o["gate3"] == "FAIL" and (o["contrast"], "data_quality") not in have]
with open(q, "w", newline="", encoding="utf-8") as fh: w = csv.DictWriter(fh, list(L[0])); w.writeheader(); w.writerows(L + add)
f = [o for o in out if o["gate3"] == "FAIL"]; print("GATE3", len(out), "contrasts | FAIL", len(f)); [print(" ", o) for o in f]
lo = sorted(out, key=lambda o: o["median_pairwise_r"] if o["median_pairwise_r"] == o["median_pairwise_r"] else 9)[:12]; print("lowest:", [(o["contrast"], o["median_pairwise_r"], o["gate3"]) for o in lo])
