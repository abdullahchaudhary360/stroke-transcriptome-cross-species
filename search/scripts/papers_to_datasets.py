# Find datasets through the literature: every PubMed paper on stroke omics in a date range -> open full text (Europe PMC API)
# -> pull out data accession numbers (GEO, ArrayExpress, SRA/ENA, China GSA/OMIX, Synapse). Catches data the GEO keyword search misses.
# Usage: python3.12 -I papers_to_datasets.py <out_dir> <mindate YYYY/MM/DD> <maxdate YYYY/MM/DD>
import json, re, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

OUT, MIN, MAX = sys.argv[1:4]
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TERM = ('(stroke[tiab] OR "cerebral ischemia"[tiab] OR "cerebral ischaemia"[tiab] OR "brain ischemia"[tiab] OR MCAO[tiab] OR '
        '"middle cerebral artery occlusion"[tiab] OR "cerebral infarction"[tiab] OR photothrombotic[tiab]) AND '
        '(transcriptom*[tiab] OR "single-cell"[tiab] OR "single cell"[tiab] OR "single-nucleus"[tiab] OR "RNA-seq"[tiab] OR "RNA sequencing"[tiab] '
        'OR snRNA*[tiab] OR scRNA*[tiab] OR "spatial transcriptom*"[tiab] OR ATAC*[tiab] OR "chromatin accessibility"[tiab] OR methylom*[tiab] '
        'OR proteom*[tiab] OR "gene expression profil*"[tiab] OR microarray[tiab] OR multi-omic*[tiab] OR multiomic*[tiab])')
ACC = re.compile(r"\b(GSE\d{4,6}|E-MTAB-\d{3,6}|E-GEOD-\d{3,6}|PRJNA\d{5,7}|PRJEB\d{4,6}|SRP\d{5,7}|CRA\d{6}|HRA\d{6}|PRJCA\d{6,8}|OMIX\d{5,7}|syn\d{7,9})\b")

def get(url, js=True):
    for i in range(5):
        try:
            d = urllib.request.urlopen(url, timeout=25).read()
            return json.loads(d) if js else d
        except Exception as e: err = e; time.sleep(2 + 3 * i)
    raise err

p = dict(db="pubmed", term=TERM, mindate=MIN, maxdate=MAX, datetype="pdat", retmax=9999, retmode="json", tool="srma-lit2data")
ids = get(E + "esearch.fcgi?" + urllib.parse.urlencode(p))["esearchresult"]["idlist"]
print("papers:", len(ids), file=sys.stderr)
recs = []
for i in range(0, len(ids), 150):
    x = ET.fromstring(get(E + "efetch.fcgi?" + urllib.parse.urlencode(dict(db="pubmed", id=",".join(ids[i:i+150]), retmode="xml", tool="srma-lit2data")), js=False))
    time.sleep(0.4)
    for a in x.findall(".//PubmedArticle"):
        ab = " ".join("".join(t.itertext()) for t in a.findall(".//AbstractText"))
        recs.append(dict(pmid=a.findtext(".//PMID"), year=a.findtext(".//PubDate/Year") or "", journal=a.findtext(".//Journal/ISOAbbreviation"),
                         title="".join(a.find(".//ArticleTitle").itertext()),
                         types=[t.text for t in a.findall(".//PublicationType")],
                         pmc=next((k.text for k in a.findall(".//ArticleId") if k.get("IdType") == "pmc"), None),
                         doi=next((k.text for k in a.findall(".//ArticleId") if k.get("IdType") == "doi"), None),
                         accessions_abstract=sorted(set(ACC.findall(ab)))))
# checkpoint: one line per finished paper, so a stall or restart never loses work
import os
CK = f"{OUT}/lit2data_{MIN[:4]}.checkpoint.jsonl"
done = {json.loads(l)["pmid"]: json.loads(l) for l in open(CK)} if os.path.exists(CK) else {}
ck = open(CK, "a")
for k, r in enumerate(recs):
    if r["pmid"] in done: recs[k] = done[r["pmid"]]; continue
    acc = set(r["accessions_abstract"])
    if r["pmc"]:
        try:
            xml = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{r['pmc']}/fullTextXML", js=False).decode("utf-8", "replace")
            acc |= set(ACC.findall(xml)); r["fulltext"] = True
        except Exception: r["fulltext"] = False
        time.sleep(0.25)
    r["accessions"] = sorted(acc)
    ck.write(json.dumps(r) + "\n"); ck.flush()
    if k % 50 == 0: print(f"{k}/{len(recs)}", file=sys.stderr, flush=True)
json.dump(dict(term=TERM, mindate=MIN, maxdate=MAX, searched=time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()), papers=recs),
          open(f"{OUT}/lit2data_{MIN[:4]}.json", "w"), indent=1)
print("done", len(recs), "with full text:", sum(1 for r in recs if r.get("fulltext")), "with accessions:", sum(1 for r in recs if r["accessions"]), file=sys.stderr)
