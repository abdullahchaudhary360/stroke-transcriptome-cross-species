# Enrich non-GEO accessions found in papers: BioProject title/organism/data type and any linked GEO series (so we don't double count).
# Usage: python3.12 -I nongeo_enrich.py <research-data dir>
import csv, glob, json, sys, time, urllib.parse, urllib.request
R = sys.argv[1]; E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def eu(f, **p):
    p.update(retmode="json", tool="srma")
    for i in range(4):
        try:
            r = json.loads(urllib.request.urlopen(E + f + "?" + urllib.parse.urlencode(p), timeout=30).read()); time.sleep(0.4); return r
        except Exception as e: err = e; time.sleep(3 + 3 * i)
    raise err
papers = []
for f in sorted(glob.glob(f"{R}/lit2data/lit2data_[0-9][0-9][0-9][0-9].json")): papers += json.load(open(f))["papers"]
cit = {}
for p in papers:
    for a in set(p["accessions"]):
        if not a.startswith("GSE"): cit.setdefault(a, []).append(p)
rows = []
for a, ps in sorted(cit.items()):
    row = dict(accession=a, archive=("NCBI/ENA BioProject" if a.startswith("PRJ") and not a.startswith("PRJCA") else "China GSA (PRJCA)" if a.startswith("PRJCA")
               else "NCBI SRA" if a.startswith("SRP") else "China GSA (CRA)" if a.startswith("CRA") else "China GSA-Human (controlled)" if a.startswith("HRA")
               else "China OMIX" if a.startswith("OMIX") else "Synapse" if a.startswith("syn") else "ArrayExpress"),
               cited_by=len(ps), first_paper_pmid=ps[0]["pmid"], first_paper_year=ps[0]["year"], first_paper_title=ps[0]["title"][:200],
               project_title="", organism="", linked_GEO="")
    try:
        if a.startswith(("PRJNA", "PRJEB")):
            ids = eu("esearch.fcgi", db="bioproject", term=f"{a}[PRJA]")["esearchresult"]["idlist"]
            if ids:
                s = eu("esummary.fcgi", db="bioproject", id=ids[0])["result"][ids[0]]
                row["project_title"] = s.get("project_title", "")[:200]; row["organism"] = s.get("organism_name", "")
                l = eu("elink.fcgi", dbfrom="bioproject", db="gds", id=ids[0])["linksets"][0].get("linksetdbs", [])
                g = [x for ls in l for x in ls.get("links", [])]
                if g:
                    s2 = eu("esummary.fcgi", db="gds", id=",".join(g[:20]))["result"]
                    row["linked_GEO"] = ";".join(sorted({s2[u]["accession"] for u in s2["uids"] if s2[u]["accession"].startswith("GSE")}))
        elif a.startswith("SRP"):
            ids = eu("esearch.fcgi", db="sra", term=f"{a}[Accession]", retmax=1)["esearchresult"]["idlist"]
            if ids:
                x = eu("esummary.fcgi", db="sra", id=ids[0])["result"][ids[0]]["expxml"]
                import re
                t = re.search(r'<Study acc="[^"]*" name="([^"]*)"', x); o = re.search(r'ScientificName="([^"]*)"', x)
                row["project_title"] = (t.group(1) if t else "")[:200]; row["organism"] = o.group(1) if o else ""
    except Exception as e:
        row["project_title"] = f"lookup failed: {e}"
    rows.append(row)
with open(f"{R}/lit2data/non_geo_accessions.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(len(rows), "written; with linked GEO:", sum(1 for r in rows if r["linked_GEO"]))
