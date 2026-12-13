"""DE for the eligible datasets found by the repeat search (Amendment 3): same functions as rescreen_de.py, reported separately, NOT pooled.  python repeat_de.py <rerun dir>"""
import re, sys, os
src = open(os.path.join(os.path.abspath(sys.argv[1]), "code", "rescreen_de.py"), encoding="utf-8").read()
src = src.replace('"de_new"', '"de_repeat"').replace('added after the second screening, 13 Dec 2026', 'repeat search of 13 Dec 2026')
new = '''RAW = os.path.join(B, "repeat-search", "raw")
def r1(): return pd.read_csv(os.path.join(RAW, "GSE337847_counts.txt.gz"), sep="\\t", index_col=0)
def r2(): return pd.read_csv(os.path.join(RAW, "GSE250420_gene_count_matrix.csv.gz"), index_col=0)
def r3(): return pd.read_csv(os.path.join(RAW, "GSE196687_220211_MCAO-implant.txt.gz"), sep="\\t", skiprows=1, index_col=0).drop(columns="Gene Symbol")
D = {"GSE337847_p1": (r1, MM, "brain", "subacute", w("MCAO1 MCAO2 MCAO3"), w("Sham1 Sham2 Sham3"), CT, None),
 "GSE250420_p1": (r2, RR, "brain", "unknown", w("M1 M12 M23 M27"), w("S20 S24 S25 S30"), CT, None),
 "GSE196687_p1": (r3, MM, "brain", "unknown", w("vehicle1 vehicle2 vehicle3"), w("sham1 sham2 sham3"), NT, None)}
rows, gate = [], []
'''
src = src.replace("rows, gate = [], []\n", new, 1); assert "GSE250420_p1" in src
exec(compile(src, "rescreen_de.py", "exec"))
