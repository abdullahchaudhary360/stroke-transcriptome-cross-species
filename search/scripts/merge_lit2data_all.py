# All years: accession numbers found inside stroke-omics papers vs our database searches (GEO v3 + ArrayExpress + hand-curated).
# Writes lit2data/missed_all_years.csv (GEO series we missed, with GEO metadata) and lit2data/summary_all_years.json.
# Usage: python3.12 -I merge_lit2data_all.py <research-data dir>
import collections, csv, glob, json, sys, time, urllib.parse, urllib.request
R = sys.argv[1]
papers = []
for f in sorted(glob.glob(f"{R}/lit2data/lit2data_[0-9][0-9][0-9][0-9].json")):
    papers += json.load(open(f))["papers"]
known = {r["accession"] for r in csv.DictReader(open(f"{R}/p1-geo-v3/geo_inventory.csv"))}
known |= {r["accession"] for r in csv.DictReader(open(f"{R}/arrayexpress/arrayexpress_inventory.csv"))}
known |= {r["accession"] for r in csv.DictReader(open(f"{R}/master/extra_curated.csv"))}
uses = collections.Counter(a for p in papers for a in set(p["accessions"]))
citers = collections.defaultdict(list)
for p in papers:
    for a in set(p["accessions"]): citers[a].append(p["pmid"])
missed = sorted(a for a in uses if a.startswith("GSE") and a not in known)
def get(url):
    for i in range(4):
        try: return json.loads(urllib.request.urlopen(url, timeout=25).read())
        except Exception as e: err = e; time.sleep(2 + 2 * i)
    raise err
rows = []
for i in range(0, len(missed), 100):
    q = " OR ".join(f"{a}[ACCN]" for a in missed[i:i + 100])
    ids = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(dict(db="gds", term=f"({q}) AND gse[etyp]", retmax=300, retmode="json", tool="srma")))["esearchresult"]["idlist"]
    time.sleep(0.4)
    for j in range(0, len(ids), 150):
        res = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(dict(db="gds", id=",".join(ids[j:j+150]), retmode="json", tool="srma")))["result"]
        time.sleep(0.4)
        for u in res["uids"]:
            r = res[u]
            rows.append(dict(accession=r["accession"], year=r["pdat"][:4], organism=r["taxon"], n_samples=r["n_samples"], data_type=r["gdstype"],
                             cited_by_papers=uses[r["accession"]], citing_pmids=";".join(citers[r["accession"]][:5]), title=r["title"], summary=r["summary"][:300]))
rows.sort(key=lambda r: -r["cited_by_papers"])
with open(f"{R}/lit2data/missed_all_years.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
other = collections.Counter(("E-MTAB/E-GEOD" if a.startswith("E-") else a[:3]) for a in uses if not a.startswith("GSE"))
by_year = collections.Counter(p["year"] for p in papers)
s = dict(papers=len(papers), by_year=dict(sorted(by_year.items())), with_fulltext=sum(1 for p in papers if p.get("fulltext")),
         with_accessions=sum(1 for p in papers if p["accessions"]), distinct_accessions=len(uses),
         distinct_GSE=sum(1 for a in uses if a.startswith("GSE")), missed_GSE=len(missed), missed_GSE_found_in_GEO=len(rows),
         non_GEO_archives=dict(other), non_GEO_accessions=sorted(a for a in uses if not a.startswith("GSE")), most_reused=uses.most_common(30))
json.dump(s, open(f"{R}/lit2data/summary_all_years.json", "w"), indent=1)
print(json.dumps({k: v for k, v in s.items() if k not in ("most_reused", "non_GEO_accessions")}, indent=1))
