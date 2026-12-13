# Print the distinct sample labels (title, source, characteristics) of GEO series, to resolve hand-check "C" items.
# Caches raw SOFT text in master/handcheck/soft_cache/. Usage: python3.12 -I sample_labels.py <cache_dir> GSE1 GSE2 ...
import collections, os, re, sys, time, urllib.request
C = sys.argv[1]; os.makedirs(C, exist_ok=True)
for gse in sys.argv[2:]:
    p = f"{C}/{gse}.txt"
    if not os.path.exists(p):
        for i in range(4):
            try:
                t = urllib.request.urlopen(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief", timeout=30).read().decode("utf-8", "replace"); break
            except Exception as e: t = ""; time.sleep(3 + 3 * i)
        open(p, "w").write(t); time.sleep(0.4)
    t = open(p).read()
    vals = collections.Counter()
    for line in t.splitlines():
        m = re.match(r"!Sample_(title|source_name_ch1|characteristics_ch1|organism_ch1) = (.*)", line)
        if m:
            v = m.group(2)
            if m.group(1) == "title": v = re.sub(r"[\s_-]*(rep|replicate|#)?\s*\d+$", "", v, flags=re.I)  # collapse replicate numbers
            vals[f"{m.group(1)[:4]}:{v[:60]}"] += 1
    n = t.count("^SAMPLE")
    print(f"## {gse} n={n} | " + " ; ".join(f"{k}({c})" for k, c in vals.most_common(14)))
