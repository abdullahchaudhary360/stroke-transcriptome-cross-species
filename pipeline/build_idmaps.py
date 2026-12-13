"""Ensembl release-116 GTFs -> annotation/<prefix>_ids.tsv.gz (gene_id, transcript_id, gene_name, gene_biotype, projection_parent_gene).
   python build_idmaps.py research-data   (one table per GTF in annotation/)"""
import glob, gzip, os, re, sys
A = os.path.join(sys.argv[1], "annotation"); kv = re.compile(r'(\w+) "([^"]*)"')
for f in sorted(glob.glob(os.path.join(A, "*.gtf.gz"))):
    out = f.replace(".gtf.gz", "_ids.tsv.gz"); seen = set(); n = 0
    with gzip.open(f, "rt") as g, gzip.open(out, "wt") as o:
        o.write("gene_id\ttranscript_id\tgene_name\tgene_biotype\tprojection_parent_gene\n")
        for l in g:
            if l.startswith("#"): continue
            p = l.split("\t", 9)
            if len(p) < 9 or p[2] not in ("gene", "transcript"): continue
            a = dict(kv.findall(p[8])); key = (a.get("gene_id"), a.get("transcript_id", ""))
            if key in seen: continue
            seen.add(key); n += 1
            o.write("\t".join([a.get("gene_id", ""), a.get("transcript_id", ""), a.get("gene_name", ""), a.get("gene_biotype", ""), a.get("projection_parent_gene", "").split(".")[0]]) + "\n")
    print(os.path.basename(out), n)
