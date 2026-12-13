# One master list of every dataset decision for Paper 1 (GEO human + animal hand-checks, ArrayExpress/primate curation,
# literature-found GEO and non-GEO datasets) + PRISMA-style counts. Usage: python3.12 -I build_master.py <research-data dir>
import collections, csv, json, sys
R = sys.argv[1]; M = f"{R}/master"
inv = {r["accession"]: r for r in csv.DictReader(open(f"{R}/p1-geo-v3/geo_inventory.csv"))}
rows = {}
def add(acc, source, species, layer, decision, reason, n="", tissue=""):
    if acc in rows and rows[acc]["decision"] != "EXCLUDE" and decision == "EXCLUDE": return
    rows[acc] = dict(accession=acc, source=source, species=species, layer=layer, n_samples=n, tissue_or_model=tissue, decision=decision, reason=reason)
norm = lambda d: ("INCLUDE primary" if d.startswith("INCLUDE") and "secondary" not in d and "LAYER" not in d else
                  "INCLUDE secondary layer" if ("secondary" in d or d.startswith("LAYER")) else "CHECK" if d.startswith("CHECK") else "EXCLUDE")
for r in csv.DictReader(open(f"{R}/p1-geo/human_curated.csv")):
    g = inv.get(r["accession"], {}); add(r["accession"], "GEO", "Homo sapiens", g.get("layer", "mRNA"), norm(r["decision"]), r["reason"], r["n_samples"], r["tissue"])
for r in csv.DictReader(open(f"{M}/human_curated_v3_additions.csv")):
    add(r["accession"], "GEO", "Homo sapiens", r["layer"], norm(r["decision"]), r["reason"], r["n_samples"], r["title"][:80])
for r in csv.DictReader(open(f"{M}/ANIMAL_AND_EXCLUDED_HANDCHECK.csv")):
    add(r["accession"], "GEO", r["organism"], r["layer"], r["hand_decision"], r["reason"], r["n_samples"], r["title"][:80])
for r in csv.DictReader(open(f"{M}/extra_curated.csv")):
    if r["accession"] == "NONE" or r["source"] != "ArrayExpress": continue
    add(r["accession"], "ArrayExpress", r["species"], r["layer"], norm(r["decision"].replace("(check)", "").strip()) if "check" not in r["decision"] else "CHECK", r["note"] or r["tissue/model"], r["samples"], r["tissue/model"])
add("GSE191183", "GEO (found via literature)", "Mus musculus", "mRNA", "INCLUDE primary", "ischaemic cortex vs control (brain + skull; use brain)", "18", "cortex")
for r in csv.DictReader(open(f"{M}/NON_GEO_CANDIDATES.csv")):
    d = {"CANDIDATE primary": "INCLUDE primary", "CANDIDATE secondary layer": "INCLUDE secondary layer"}.get(r["decision"], "CHECK")
    add(r["accession"], r["archive"], r["organism"] or ("Homo sapiens" if "HUMAN" in r["note"] else "Rattus norvegicus" if r["note"].startswith("rat") else "Mus musculus" if "mouse" in r["note"] else "?"), "", d, r["note"] + " | " + r["what_it_needs"], "", "")
out = sorted(rows.values(), key=lambda r: (r["decision"], r["species"], r["accession"]))
with open(f"{M}/MASTER_DATASET_DECISIONS.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
sp = lambda s: ("human" if s.startswith("Homo") or s == "human" or "HUMAN" in s else "primate" if any(k in s.lower() for k in ["macaca", "monkey", "macaque", "marmoset", "callithrix"])
               else "rat" if "rattus" in s.lower() or s == "rat" else "mouse" if "mus " in s.lower() or s.lower().startswith("mouse") or s == "Mus musculus" else "other/unknown")
c = collections.Counter((r["decision"], sp(r["species"])) for r in out)
summary = {d: {k: v for (dd, k), v in c.items() if dd == d} for d in sorted({d for d, _ in c})}
summary["total_records"] = len(out)
json.dump(summary, open(f"{M}/master_counts.json", "w"), indent=1); print(json.dumps(summary, indent=1))
