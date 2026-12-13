"""Figure 1 data: every registered contrast -> analysed / excluded (reason) / blocked (reason). Writes figures/fig1_*.tsv; asserts totals."""
import csv, collections, os, sys
R = sys.argv[1] if len(sys.argv) > 1 else r"research-data"; O = os.path.join(R, "figures"); os.makedirs(O, exist_ok=True)
A = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(R, "meta", "ANALYSIS_SET.csv"), encoding="utf-8"))}
D = {r["contrast"]: r for r in csv.DictReader(open(os.path.join(R, "de", "DE_INDEX.csv"), encoding="utf-8")) if r["status"] == "ok"}
Q = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(R, "qc", "QC_LOG.csv"), encoding="utf-8")): Q[r["contrast"]].append(r)
SP = {"Rattus": "Rattus norvegicus"}
rows = []
for c, a in A.items():
    rs = Q.get(c, []); res = {r["result"] for r in rs}
    if c in D: st, why = "analysed", ""
    elif "DROP" in res: st, why = "excluded", next(r["check"] for r in rs if r["result"] == "DROP")
    elif res & {"FAIL", "MANUAL"}: st, why = "blocked", next(r["check"] for r in rs if r["result"] in ("FAIL", "MANUAL"))
    else: st, why = "blocked", "not run / pending" if rs else "no QC record"
    d = D.get(c, {})
    rows.append(dict(contrast=c, accession=a["accession"], species=SP.get(a["species"], a["species"]), tissue=a["tissue_class"], phase=a["phase"],
                     platform=a["platform"], n_stroke=d.get("n_stroke", a["n_stroke"]), n_control=d.get("n_control", a["n_control"]), status=st, reason=why, method=d.get("method", "")))
assert len(rows) == len(A) and len({r["contrast"] for r in rows}) == len(rows)
assert sum(r["status"] == "analysed" for r in rows) == len(D), "every DE result must map to a registered contrast"
with open(os.path.join(O, "fig1_contrasts.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
print("total", len(rows), collections.Counter(r["status"] for r in rows))
for k, v in sorted(collections.Counter((r["status"], r["reason"]) for r in rows if r["status"] != "analysed").items()): print(" ", k, v)
an = [r for r in rows if r["status"] == "analysed"]
for s, g in sorted(collections.defaultdict(list, {k: [r for r in an if r["species"] == k] for k in {r["species"] for r in an}}).items()):
    print(s, "contrasts", len(g), "datasets", len({r["accession"] for r in g}), "brain", sum(r["tissue"] == "brain" for r in g), "blood", sum(r["tissue"] == "blood" for r in g),
          "other/unknown", sum(r["tissue"] not in ("brain", "blood") for r in g), "samples(sum arms)", sum(int(r["n_stroke"]) + int(r["n_control"]) for r in g))
# unique samples (a shared control counted once): arms as used in DE (verified overrides first), minus QC-removed samples
import json
G = {r["contrast_id"]: r for r in csv.DictReader(open(os.path.join(R, "meta", "contrasts_by_phase_gsms.csv"), encoding="utf-8"))}
OV = json.load(open(os.path.join(R, "mapping", "verified_overrides.json"), encoding="utf-8")).get("arms", {})
U = collections.defaultdict(set); per = []
for r in an:
    c = r["contrast"]; arm = OV.get(c, {"stroke": G[c]["stroke_gsms"].split(";"), "control": G[c]["control_gsms"].split(";")})
    rem = {x for q in Q[c] if q["result"] == "REMOVE" for x in q["detail"].split(";") if x}
    s = [g for g in arm["stroke"] if g not in rem]; k = [g for g in arm["control"] if g not in rem]
    assert len(s) == int(r["n_stroke"]) and len(k) == int(r["n_control"]), f"{c}: arm size differs from DE_INDEX"
    U[r["species"]] |= set(s) | set(k); per.append((r["species"], r["accession"], r["tissue"]))
with open(os.path.join(O, "fig1_species.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["species", "datasets", "contrasts", "brain", "blood", "other", "unique_samples"])
    for s in sorted(U):
        g = [x for x in an if x["species"] == s]
        w.writerow([s, len({x["accession"] for x in g}), len(g), sum(x["tissue"] == "brain" for x in g), sum(x["tissue"] == "blood" for x in g), sum(x["tissue"] not in ("brain", "blood") for x in g), len(U[s])])
        print("UNIQUE", s, len(U[s]))
print("UNIQUE total", sum(len(v) for v in U.values()), "F1DATA_OK")
