# Stroke datasets in EBI ArrayExpress that are NOT copies of GEO (E-GEOD-* are GEO mirrors and are already counted).
# Usage: python3.12 -I arrayexpress_inventory.py <out_dir>
import csv, json, sys, time, urllib.parse, urllib.request

OUT = sys.argv[1]
API = "https://www.ebi.ac.uk/biostudies/api/v1"
QUERIES = ["stroke", '"cerebral ischemia"', '"cerebral ischaemia"', "MCAO", '"middle cerebral artery occlusion"', '"brain ischemia"',
           '"cerebral infarction"', "photothrombotic", '"ischemic stroke"', '"ischaemic stroke"']

def get(url):
    for i in range(5):
        try: return json.loads(urllib.request.urlopen(url, timeout=90).read())
        except Exception as e: err = e; time.sleep(2 + 3 * i)
    raise err

hits = {}
for q in QUERIES:
    page = 1
    while True:
        d = get(f"{API}/arrayexpress/search?" + urllib.parse.urlencode(dict(query=q, pageSize=100, page=page)))
        for h in d.get("hits", []):
            if not h["accession"].startswith("E-GEOD"): hits.setdefault(h["accession"], h)
        if page * 100 >= d.get("totalHits", 0): break
        page += 1; time.sleep(0.3)

def attrs(node, out):
    for a in node.get("attributes", []) or []: out.setdefault(a.get("name", "").lower(), []).append(str(a.get("value", "")))
    for s in node.get("subsections", []) or []:
        for x in (s if isinstance(s, list) else [s]): attrs(x, out)
    return out

rows = []
for acc, h in sorted(hits.items()):
    try: st = get(f"{API}/studies/{acc}"); a = attrs(st, attrs(st.get("section", {}), {}))
    except Exception: a = {}
    rows.append(dict(accession=acc, year=(h.get("release_date") or "")[:4], title=h.get("title", ""),
                     organism="; ".join(sorted(set(a.get("organism", [])))), study_type="; ".join(sorted(set(a.get("study type", [])))),
                     samples=h.get("files") and "", description=" ".join(a.get("description", []))[:500]))
    time.sleep(0.25)
with open(f"{OUT}/arrayexpress_inventory.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("non-GEO ArrayExpress studies:", len(rows), file=sys.stderr)
