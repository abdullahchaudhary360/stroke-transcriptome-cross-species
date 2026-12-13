import csv, shutil, sys
p = r"research-data\meta\DATASET_COVARIATES.csv"; shutil.copyfile(p, p + ".bak_20261207")
rows = list(csv.DictReader(open(p, encoding="utf-8"))); f = list(rows[0])
col = "age_class"; assert col in f, f
fix = {"GSE142361", "GSE145265", "GSE196266"}; n = 0
for r in rows:
    if r["accession"] in fix:
        assert r[col] == "multiple groups: young to middle-aged", (r["accession"], r[col]); r[col] = "multiple groups: young to aged"; n += 1
assert n == 3
w = csv.DictWriter(open(p, "w", newline="", encoding="utf-8"), f); w.writeheader(); w.writerows(rows)
print("age class fixed for", sorted(fix), "(18 months = 78 weeks is aged by the registered cut-off >= 18 months; was rounded below 78.21 weeks)")
