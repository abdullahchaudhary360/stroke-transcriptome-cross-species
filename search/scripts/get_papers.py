# Download open-access PDFs from Europe PMC for a list of PMIDs; papers without a free PMC copy are listed with their DOI.
# Usage: python3.12 -I get_papers.py <out_dir> <pmid> [<pmid> ...]
import json, os, re, sys, time, urllib.parse, urllib.request

OUT, PMIDS = sys.argv[1], sys.argv[2:]
os.makedirs(OUT, exist_ok=True)

def get(url):
    for i in range(4):
        try: return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "srma-paper-fetch"}), timeout=120).read()
        except Exception as e: err = e; time.sleep(2 + 3 * i)
    raise err

index = []
for pmid in PMIDS:
    q = urllib.parse.urlencode(dict(query=f"EXT_ID:{pmid} AND SRC:MED", format="json", resultType="core"))
    hits = json.loads(get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + q))["resultList"]["result"]
    if not hits: index.append(dict(pmid=pmid, status="not found")); continue
    h = hits[0]
    first = (h.get("authorString") or "").split(",")[0].split(" ")[0] or "Anon"
    name = re.sub(r"[^A-Za-z0-9]+", "_", f"{first}_{h.get('pubYear','')}_{h.get('journalInfo',{}).get('journal',{}).get('isoabbreviation','')}_{pmid}")[:90] + ".pdf"
    rec = dict(pmid=pmid, title=h.get("title"), year=h.get("pubYear"), journal=h.get("journalInfo", {}).get("journal", {}).get("title"),
               doi=h.get("doi"), pmcid=h.get("pmcid"), open_access=h.get("isOpenAccess") == "Y", file=None)
    if rec["pmcid"]:
        # Europe PMC's official full-text API (the PDF renderer sits behind a bot wall, so we use the XML and convert it).
        try:
            xml = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{rec['pmcid']}/fullTextXML")
            base = os.path.join(OUT, name[:-4]); open(base + ".xml", "wb").write(xml)
            ok = os.system(f'pandoc -f jats -t html5 -s --metadata title="{pmid}" "{base}.xml" -o "{base}.html" 2>/dev/null') == 0
            rec["file"] = os.path.basename(base) + (".html" if ok else ".xml")
        except Exception as e: rec["error"] = str(e)[:80]
    rec["status"] = "full text downloaded" if rec["file"] else "no free full text: get PDF via HUST library (DOI link)"
    index.append(rec); print(pmid, rec["status"], file=sys.stderr); time.sleep(0.5)
json.dump(index, open(os.path.join(OUT, "papers_index.json"), "w"), indent=1)
