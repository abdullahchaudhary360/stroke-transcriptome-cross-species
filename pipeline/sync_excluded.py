"""Remove DE rows (outputs kept, renamed .excluded) of every contrast that is excluded (verified_overrides 'exclude' or any DROP/FAIL in QC_LOG), so downstream steps see only included contrasts.
   python sync_excluded.py research-data"""
import csv, json, os, sys
R = sys.argv[1]; X = set(json.load(open(os.path.join(R, "mapping", "verified_overrides.json"), encoding="utf-8"))["exclude"])
X |= {r["contrast"] for r in csv.DictReader(open(os.path.join(R, "qc", "QC_LOG.csv"), encoding="utf-8")) if r["result"] in ("DROP", "FAIL", "MANUAL")}
d = os.path.join(R, "de", "DE_INDEX.csv"); D = list(csv.DictReader(open(d, encoding="utf-8"))); gone = [r["contrast"] for r in D if r["contrast"] in X]
with open(d, "w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, list(D[0])); w.writeheader(); w.writerows(r for r in D if r["contrast"] not in X)
for c in gone:
    p = os.path.join(R, "de", f"{c}.tsv.gz")
    if os.path.exists(p): os.replace(p, p + ".excluded")
print("SYNC_EXCLUDED removed", len(gone), gone, "| DE rows now", len(D) - len(gone))
