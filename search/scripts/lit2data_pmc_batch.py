# Faster second pass for papers_to_datasets.py: fetch the remaining full texts from NCBI PMC (efetch db=pmc) 20 at a time,
# finish the checkpoint, then write lit2data_<year>.json. Usage: python3.12 -I lit2data_pmc_batch.py <out_dir> <year>
import json, os, re, sys, time, urllib.parse, urllib.request
OUT, Y = sys.argv[1], sys.argv[2]
sys.argv = ["x", OUT, f"{Y}/01/01", f"{Y}/12/31"]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "papers_to_datasets.py")).read()
exec(src[:src.index("# checkpoint:")])          # reuses TERM, ACC, get() and builds recs from PubMed
CK = f"{OUT}/lit2data_{Y}.checkpoint.jsonl"
done = {}
if os.path.exists(CK):
    for l in open(CK):
        r = json.loads(l); done[r["pmid"]] = r
todo = [r for r in recs if r["pmid"] not in done]
print("already done", len(done), "to do", len(todo), file=sys.stderr, flush=True)
ck = open(CK, "a")
for r in [r for r in todo if not r["pmc"]]:
    r["accessions"] = r["accessions_abstract"]; ck.write(json.dumps(r) + "\n"); done[r["pmid"]] = r
withpmc = [r for r in todo if r["pmc"]]
for i in range(0, len(withpmc), 20):
    batch = withpmc[i:i + 20]
    ids = ",".join(r["pmc"].replace("PMC", "") for r in batch)
    try:
        xml = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(dict(db="pmc", id=ids, tool="srma-lit2data")), js=False).decode("utf-8", "replace")
        arts = re.split(r"(?=<article[ >])", xml)
    except Exception as e:
        arts = []; print("batch failed", i, e, file=sys.stderr)
    for r in batch:
        num = r["pmc"].replace("PMC", "")
        a = next((x for x in arts if re.search(rf'pub-id-type="(?:pmc|pmcid|pmcaid)">(?:PMC)?{num}<', x)), "")
        r["fulltext"] = bool(a and "<body" in a)
        r["accessions"] = sorted(set(r["accessions_abstract"]) | set(ACC.findall(a)))
        ck.write(json.dumps(r) + "\n"); done[r["pmid"]] = r
    ck.flush(); time.sleep(0.4)
    print(f"{min(i + 20, len(withpmc))}/{len(withpmc)}", file=sys.stderr, flush=True)
recs = [done[r["pmid"]] for r in recs]
json.dump(dict(term=TERM, mindate=f"{Y}/01/01", maxdate=f"{Y}/12/31", searched=time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()), papers=recs),
          open(f"{OUT}/lit2data_{Y}.json", "w"), indent=1)
print("done", len(recs), "full text:", sum(1 for r in recs if r.get("fulltext")), "with accessions:", sum(1 for r in recs if r["accessions"]), file=sys.stderr)
