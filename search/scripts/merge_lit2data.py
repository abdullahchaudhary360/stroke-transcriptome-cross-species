# Compare the accession numbers found inside 2026 papers with our database searches:
# which datasets did the GEO/ArrayExpress keyword searches MISS, and which public datasets do 2026 papers re-use most?
# Usage: python3.12 -I merge_lit2data.py <research-data dir>
import collections, csv, json, sys, time, urllib.parse, urllib.request

R = sys.argv[1]
lit = json.load(open(f"{R}/lit2data/lit2data_2026.json"))["papers"]
known = {r["accession"] for r in csv.DictReader(open(f"{R}/p1-geo-v2/geo_inventory.csv"))}
known |= {r["accession"] for r in csv.DictReader(open(f"{R}/arrayexpress/arrayexpress_inventory.csv"))}
known |= {r["accession"] for r in csv.DictReader(open(f"{R}/master/extra_curated.csv"))}

uses = collections.Counter(a for p in lit for a in p["accessions"])
missed = sorted(a for a in uses if a.startswith("GSE") and a not in known)

def get(url):
    for i in range(4):
        try: return json.loads(urllib.request.urlopen(url, timeout=25).read())
        except Exception as e: err = e; time.sleep(2 + 2 * i)
    raise err

rows = []
for i in range(0, len(missed), 100):
    q = " OR ".join(f"{a}[ACCN]" for a in missed[i:i + 100])
    ids = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(dict(db="gds", term=f"({q}) AND gse[etyp]", retmax=200, retmode="json", tool="srma")))["esearchresult"]["idlist"]
    time.sleep(0.4)
    if not ids: continue
    res = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(dict(db="gds", id=",".join(ids), retmode="json", tool="srma")))["result"]
    time.sleep(0.4)
    for u in res["uids"]:
        r = res[u]
        rows.append(dict(accession=r["accession"], year=r["pdat"][:4], organism=r["taxon"], n_samples=r["n_samples"], data_type=r["gdstype"],
                         cited_by_2026_papers=uses[r["accession"]], title=r["title"], summary=r["summary"][:300]))
with open(f"{R}/lit2data/missed_by_keyword_search.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["accession"]); w.writeheader(); w.writerows(rows)
other = collections.Counter(a[:3] if not a.startswith("E-") else "E-MTAB/E-GEOD" for a in uses if not a.startswith("GSE"))
summary = dict(papers=len(lit), with_fulltext=sum(1 for p in lit if p.get("fulltext")), with_accessions=sum(1 for p in lit if p["accessions"]),
               distinct_accessions=len(uses), distinct_GSE=sum(1 for a in uses if a.startswith("GSE")), missed_GSE=len(missed),
               missed_GSE_found_in_GEO=len(rows), non_GEO_archives=dict(other),
               most_reused=uses.most_common(25))
json.dump(summary, open(f"{R}/lit2data/summary_2026.json", "w"), indent=1)
print(json.dumps({k: v for k, v in summary.items() if k != "most_reused"}, indent=1))
