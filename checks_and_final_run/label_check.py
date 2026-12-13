"""Are gene labels right in every dataset? Mean control expression per gene of each comparison against the median profile of the
other datasets of the same species and tissue (Spearman, human-orthologue symbols). Wrong labels give a value near 0."""
import pandas as pd, numpy as np, sys
R=sys.argv[1]; D=pd.read_csv(R+'/de/DE_INDEX.csv'); D=D[(D.status=='ok')]
P={}
for r in D.itertuples():
    X=pd.read_csv(f'{R}/de/expr/{r.contrast}.tsv.gz',sep='\t',index_col=0); X.index=X.index.astype(str)
    f=pd.read_csv(f'{R}/genemap_featmap/featmap/{r.contrast}.tsv.gz',sep='\t',dtype=str); f=f[f.feature.isin(X.index)]
    C=X.iloc[:,r.n_stroke:].apply(pd.to_numeric,errors='coerce')
    if str(r.method).startswith('DESeq2'): C=np.log2(C/C.sum()*1e6+1)
    m=C.mean(axis=1); m=m[~m.index.duplicated()]; s=pd.Series(m.reindex(f.feature).to_numpy(),index=f.gene_human).dropna(); P[r.contrast]=s.groupby(level=0).max()
M=pd.DataFrame(P).rank(); out=[]
for (sp,t),g in D.groupby(['species','tissue']):
    for r in g.itertuples():
        o=[c for c,a in zip(g.contrast,g.accession) if a!=r.accession]
        if len(o)<3: continue
        ref=M[o].median(axis=1); j=M[r.contrast].notna()&ref.notna(); out.append((r.contrast,sp,t,r.method[:34],int(j.sum()),M.loc[j,r.contrast].corr(ref[j],method='spearman')))
d=pd.DataFrame(out,columns=['contrast','species','tissue','method','genes','rho']).sort_values('rho'); d.to_csv('LABEL_CHECK.csv',index=False)
print(d.rho.describe().round(3).to_string()); print(d.head(45).round(3).to_string(index=False))
