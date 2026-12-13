"""GPL21827 (Arraystar Human LncRNA V4) lists probe sequences but no gene names: protein-coding probes -> gene by exact 60-mer match to Ensembl 116 cDNA (protein-coding transcripts). python map_gpl21827.py <newdata/plat>"""
import sys, gzip, pandas as pd
d = sys.argv[1]; L = open(f"{d}/GPL21827.txt").read().splitlines(); i = L.index("!platform_table_begin"); t = pd.DataFrame([x.split("\t") for x in L[i + 2:] if x.startswith("ASHG")], columns=L[i + 1].split("\t")); print(t.TRANSCRIPT_TYPE.value_counts().to_dict())
t = t[t.TRANSCRIPT_TYPE.str.contains("coding") & ~t.TRANSCRIPT_TYPE.str.contains("non")]; S = {}
for a, s in zip(t.ID, t.SEQUENCE): S.setdefault(s, []).append(a)
n = set(map(len, S)); print("probe lengths", n); hit = {a: set() for a in t.ID}
def flush(h, q):
    if h is None or "transcript_biotype:protein_coding" not in h or "gene_symbol:" not in h or "CHR_" in h.split()[2]: return
    g = h.split("gene_symbol:")[1].split()[0]
    for k in n:
        for j in range(len(q) - k + 1):
            x = q[j:j + k]
            if x in S:
                for a in S[x]: hit[a].add(g)
h, q = None, []
for l in gzip.open(f"{d}/Homo_sapiens.cdna.fa.gz", "rt"):
    if l[0] == ">": flush(h, "".join(q)); h, q = l, []
    else: q.append(l.strip())
flush(h, "".join(q)); m = pd.Series({a: next(iter(v)) for a, v in hit.items() if len(v) == 1}); print("coding probes", len(t), "one gene", len(m), "none", sum(not v for v in hit.values()), "several", sum(len(v) > 1 for v in hit.values()))
m.rename("GENE_SYMBOL").rename_axis("ID").to_csv(f"{d}/GPL21827_symbols.csv")
