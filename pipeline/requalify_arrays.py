"""Re-run Gate 1 + Gate 2 (array) for selected contrasts with the current qc_p1 code and replace only their rows in qc/QC_LOG.csv.
   python requalify_arrays.py research-data GSE23160_p1 GSE23160_p2 ..."""
import csv, os, sys
R = sys.argv[1]; ids = set(sys.argv[2:]); sys.argv = [sys.argv[0], R]
import qc_p1 as Q
aset = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(Q.META, "ANALYSIS_SET.csv"), encoding="utf-8"))}
gs = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(Q.META, "contrasts_by_phase_gsms.csv"), encoding="utf-8")) if r["contrast_id"] in ids}
f = os.path.join(Q.QC, "QC_LOG.csv"); L = list(csv.DictReader(open(f, encoding="utf-8"))); keep = [r for r in L if r["contrast"] not in ids]; new = []  # full re-qualification of these contrasts; new = []
for cid, c in gs.items():
    acc = c["accession"]; sheet = {r["gsm"]: r for r in csv.DictReader(open(os.path.join(Q.META, "sample_sheets", f"{acc}.tsv"), encoding="utf-8"), delimiter="\t")}
    meta, expr, _ = Q.series_matrix(acc); g1, s, k = Q.gate1(c, sheet, meta); rows = [("gate1",) + x for x in g1]
    if all(x[1] == "pass" for x in g1):
        if aset[cid]["files_note"] == "series matrix" and expr:
            g2, rm = Q.gate2_array(acc, cid, s, k, expr); rows += [("gate2",) + x for x in g2]
            left = (len([x for x in s if x not in rm]), len([x for x in k if x not in rm])); rows.append(("gate2", "n_after_removal", "pass" if min(left) >= 2 else "DROP", f"{left[0]} vs {left[1]}"))
        else: rows.append(("gate2", "expression_qc", "pending", f"stage 2: {aset[cid]['files_note']}"))  # non-array data: stage 2 picks this up
    new += [dict(dataset=acc, contrast=cid, gate=a, check=b, result=r_, detail=d) for a, b, r_, d in rows]
with open(f, "w", newline="", encoding="utf-8") as fh: w = csv.DictWriter(fh, list(L[0])); w.writeheader(); w.writerows(keep + new)
print("REQUALIFIED", sorted(gs), [(r["contrast"], r["check"], r["result"]) for r in new if r["result"] not in ("pass", "pending")])
