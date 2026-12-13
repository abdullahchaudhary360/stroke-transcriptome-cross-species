# Paper 1 dataset inventory: every public stroke expression dataset in NCBI GEO (human, mouse, rat),
# screened with pre-written keyword rules, then per-sample sex / age / group counted from GEO sample records.
# Usage: python3.12 -I geo_inventory.py <out_dir>
import csv, json, re, sys, time, urllib.parse, urllib.request
from collections import Counter

OUT = sys.argv[1]
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
# v3: bare "stroke" added after the 2026 literature check showed key datasets (e.g. GSE58294 "cardioembolic stroke", GSE174574) were missed
TERM = ('(stroke OR "ischemic stroke" OR "ischaemic stroke" OR "cerebral ischaemia" OR "cardioembolic" OR "cerebral ischemia" OR "brain ischemia" OR "middle cerebral artery occlusion" '
        'OR MCAO OR tMCAO OR pMCAO OR "photothrombotic" OR "cerebral infarction" OR "focal ischemia" OR "acute stroke" OR "stroke patients") '
        'AND gse[etyp]')
# v2 (9 Nov 2026 evening): all species, all molecular layers; plants/microbes are dropped by the "other organism" rule below.
ANIMALS = {"Homo sapiens", "Mus musculus", "Rattus norvegicus", "Danio rerio", "Oryctolagus cuniculus", "Macaca mulatta",
           "Macaca fascicularis", "Sus scrofa", "Ovis aries", "Canis lupus familiaris", "Callithrix jacchus", "Meriones unguiculatus",
           "Felis catus", "Bos taurus", "Capra hircus", "Gallus gallus", "Xenopus laevis", "Chlorocebus sabaeus"}

def fetch(url, as_json=True):
    for i in range(5):
        try:
            data = urllib.request.urlopen(url, timeout=90).read()
            return json.loads(data) if as_json else data.decode("utf-8", "replace")
        except Exception as e:
            err = e; time.sleep(2 + 3 * i)
    raise err

def eu(path, **p):
    p.update(tool="srma-dataset-count", retmode="json")
    return fetch(E + path + "?" + urllib.parse.urlencode(p))

def has(txt, *ws): return any(w in txt for w in ws)

def occlusion(t):
    """Occlusion time in minutes if the text states it near MCAO/occlusion/ischemia, e.g. '60 min MCAO' or 'MCAO for 90 min'."""
    m = (re.search(r"(\d{2,3})[ -]?min(?:ute)?s?\b[^.]{0,40}?(?:mcao|occlusion|ischemi|ischaemi)", t)
         or re.search(r"(?:mcao|occlusion)[^.]{0,25}?(\d{2,3})[ -]?min", t))
    return m.group(1) if m else ""

def classify(r):
    t = (r["title"] + " " + r["summary"]).lower()
    c = dict(
        single_cell=has(t, "single-cell", "single cell", "scrna", "snrna", "single-nucleus", "single nucleus", "10x genomics"),
        spatial=has(t, "spatial transcriptom", "visium", "stereo-seq", "merfish", "spatially resolved"),
        model=("tMCAO" if has(t, "tmcao", "transient middle cerebral", "transient mcao", "transient focal", "reperfusion")
               else "pMCAO" if has(t, "pmcao", "permanent middle cerebral", "permanent mcao", "permanent focal", "dmcao", "distal middle cerebral")
               else "MCAO (type not stated)" if has(t, "mcao", "middle cerebral artery occlusion")
               else "photothrombotic" if has(t, "photothrombo")
               else "human stroke" if r["taxon"] == "Homo sapiens" else "other/unclear"),
        brain=has(t, "brain", "cortex", "cortical", "striatum", "hippocamp", "infarct", "penumbra", "microglia", "astrocyte", "neuron", "ischemic hemisphere"),
        blood=has(t, "blood", "pbmc", "plasma", "leukocyte", "monocyte", "neutrophil", "serum", "platelet", "thrombus", "exosome", "extracellular vesicle"),
        hemorrhage=has(t, "hemorrhag", "haemorrhag", "intracerebral h", " ich ", "subarachnoid"),
        in_vitro=has(t, "cultured", "cell line", "ipsc", "induced pluripotent", "organoid", "oxygen-glucose", "oxygen glucose", "ogd",
                     "in vitro", "primary culture", "bv2", "bv-2", "pc12", "sh-sy5y", "huvec", "bend.3", "bend3", "on-chip"),
        mrna=r["gdstype"].lower().startswith("expression profiling") or "expression profiling" in r["gdstype"].lower(),
        sequencing="sequencing" in r["gdstype"].lower(),
        layer=("chromatin (ATAC/ChIP/CUT&Tag)" if has(t + r["gdstype"].lower(), "atac", "chip-seq", "cut&tag", "cut&run", "chromatin", "genome binding", "occupancy")
               else "DNA methylation" if "methylation" in r["gdstype"].lower() or has(t, "methylation profil", "methylome")
               else "non-coding RNA" if "non-coding" in r["gdstype"].lower() or has(t, "mirna", "microrna", "lncrna", "circrna", "trna fragment")
               else "mRNA" if "expression profiling" in r["gdstype"].lower() else "other"),
        occlusion_min=occlusion(t),
    )
    reasons = []
    if r["taxon"] not in ANIMALS: reasons.append("mixed or other organism")
    if c["hemorrhage"]: reasons.append("haemorrhagic stroke")
    if c["in_vitro"]: reasons.append("cells / in vitro only")
    if c["layer"] == "other": reasons.append("data type unclear / not omics")
    if not (c["brain"] or c["blood"]): reasons.append("tissue not brain or blood")
    c["screen"] = "candidate" if not reasons else "excluded"
    c["exclude_reason"] = "; ".join(reasons)
    return c

def samples(gse):
    """Per-sample characteristics from GEO's sample records (SOFT text)."""
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief"
    txt = fetch(url, as_json=False); time.sleep(0.35)
    out = []
    for block in txt.split("^SAMPLE")[1:]:
        title = re.search(r"!Sample_title = (.*)", block)
        ch = [m.lower() for m in re.findall(r"!Sample_(?:characteristics|source_name)_ch1 = (.*)", block)]
        org = re.findall(r"!Sample_organism_ch1 = (.*)", block)
        joined = " | ".join(ch) + " | " + (title.group(1).lower() if title else "")
        sex = "unknown"
        m = re.search(r"\b(?:sex|gender)\s*:\s*([a-z]+)", joined)
        if m: sex = {"m": "male", "male": "male", "f": "female", "female": "female", "males": "male", "females": "female"}.get(m.group(1), "unknown")
        elif re.search(r"\bfemale\b", joined): sex = "female"
        elif re.search(r"\bmale\b", joined): sex = "male"
        age = re.search(r"\bage[^:|]*:\s*([^|]+)", joined)
        reg = re.search(r"\b(?:tissue|region|brain region|cell type|source)[^:|]*:\s*([^|]+)", joined)
        group = ("sham/control" if has(joined, "sham", "control", "healthy", "naive", "contralateral", "baseline") else
                 "stroke" if has(joined, "mcao", "stroke", "ischem", "isch", "infarct", "occlusion", "penumbra", "photothromb", "lesion") else "unclear")
        out.append(dict(sex=sex, age=age.group(1).strip()[:30] if age else "", group=group, organism=org[0] if org else "",
                        region=(reg.group(1).strip()[:40] if reg else (ch[0][:40] if ch else ""))))
    return out

ids = eu("esearch.fcgi", db="gds", term=TERM, retmax=5000)["esearchresult"]["idlist"]
rows = []
for i in range(0, len(ids), 200):
    res = eu("esummary.fcgi", db="gds", id=",".join(ids[i:i + 200]))["result"]; time.sleep(0.4)
    for u in res["uids"]:
        r = res[u]
        row = dict(accession=r["accession"], year=r["pdat"][:4], organism=r["taxon"], n_samples=int(r["n_samples"] or 0),
                   data_type=r["gdstype"].replace(";", "|"), platform="GPL" + r["gpl"].split(";")[0] if r.get("gpl") else "",
                   pubmed_ids="|".join(str(p) for p in r.get("pubmedids", [])), title=r["title"])
        row.update(classify(r)); row["summary"] = r["summary"][:600]
        rows.append(row)
assert len(rows) == len(ids), "summary count mismatch"

cand = [r for r in rows if r["screen"] == "candidate"]
for k, r in enumerate(cand):
    try: s = samples(r["accession"])
    except Exception as e: s = []; r["sample_fetch_error"] = str(e)[:80]
    sx, gp = Counter(x["sex"] for x in s), Counter(x["group"] for x in s)
    ages = sorted({x["age"] for x in s if x["age"]})
    r.update(gsm_found=len(s), male=sx["male"], female=sx["female"], sex_unknown=sx["unknown"],
             n_stroke=gp["stroke"], n_control=gp["sham/control"], n_group_unclear=gp["unclear"],
             ages="; ".join(ages[:8]), age_reported=bool(ages),
             regions="; ".join(sorted({x["region"] for x in s if x["region"]})[:6]))
    if k % 25 == 0: print(f"samples {k}/{len(cand)}", file=sys.stderr, flush=True)

fields = list(dict.fromkeys(k for r in rows for k in r))
with open(f"{OUT}/geo_inventory.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
json.dump(dict(search_term=TERM, searched=time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()), n_found=len(rows), n_candidates=len(cand)),
          open(f"{OUT}/geo_search_record.json", "w"), indent=1)
print("found", len(rows), "candidates", len(cand), file=sys.stderr)
