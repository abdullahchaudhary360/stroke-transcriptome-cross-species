import pandas as pd
a=pd.read_csv('research-data/genemap/LONG.tsv.gz',sep='\t'); b=pd.read_csv('research-data/genemap_check/LONG.tsv.gz',sep='\t')
for c in b.contrast.unique():
    m=a[a.contrast==c].merge(b[b.contrast==c],on='gene_human',how='outer',indicator=True); ok=(m._merge=='both'); print(c,ok.sum(),'shared;',(~ok).sum(),'differ; max |dlog2fc|',(m[ok].log2fc_x-m[ok].log2fc_y).abs().max())
