"""Original publication (PubMed ID, citation) of the datasets that are missing in meta/GSE_PUBLICATIONS.csv, from the GEO record.   python code/pubs_final.py"""
import json, time, urllib.request, urllib.parse, pandas as pd, os
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/E_final/"; E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(tool, **kw): time.sleep(0.4); return json.load(urllib.request.urlopen(E + tool + ".fcgi?" + urllib.parse.urlencode(dict(kw, retmode="json")), timeout=60))["esearchresult" if tool == "esearch" else "result"]
f = R + "meta/GSE_PUBLICATIONS.csv"; P = pd.read_csv(f, dtype=str); D = pd.read_csv(R + "de/DE_INDEX.csv"); miss = sorted(set(D[D.status == "ok"].accession) - set(P.accession)); rows = []
for a in miss:
    ids = get("esearch", db="gds", term=f"{a}[ACCN] AND gse[ETYP]")["idlist"]; s = get("esummary", db="gds", id=ids[0]); assert s[ids[0]]["accession"] == a, a
    pm = [str(x) for x in s[ids[0]].get("pubmedids", [])]; c = ""
    if pm:
        q = get("esummary", db="pubmed", id=",".join(pm)); c = " | ".join(f"{q[i]['authors'][0]['name'].rsplit(' ', 1)[0]} et al., {q[i]['pubdate'][:4]}, {q[i]['source']} (PMID {i})" for i in pm)
    rows.append(dict(accession=a, pmids=";".join(pm) or None, original_publication=c or None)); print(a, pm, c[:90])
pd.concat([P, pd.DataFrame(rows)]).to_csv(f, index=False); print("added", len(rows), "with a publication", sum(bool(r["pmids"]) for r in rows))
