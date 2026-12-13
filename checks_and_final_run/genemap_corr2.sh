#!/bin/zsh
# gene maps of the corrected comparisons: arrays keep the probe -> gene map of the earlier run (same platform, same probes); count tables go through genemap_p1_featmap.R
cd ~/stroke-transcriptome; export PATH=~/.local/share/mamba/envs/p1r/bin:$PATH; C=research-data/de_corr2; G=research-data/genemap_corr2; T=$C/nonarray; rm -rf $T $G; mkdir -p $T
awk -F, 'NR==1||!/limma \(array/' $C/DE_INDEX.csv > $T/DE_INDEX.csv; for f in $C/GSE*.tsv.gz; do cp $f $T/; done
P1_FEATMAP=1 Rscript D_final/genemap_p1_featmap.R research-data ensembl $T $G || exit 1
~/.venvs/p1/bin/python - <<'P'
import pandas as pd, shutil
C="research-data/de_corr2/"; G="research-data/genemap_corr2/"; I=pd.read_csv(C+"DE_INDEX.csv"); L=[pd.read_csv(G+"LONG.tsv.gz",sep="\t")]
for r in I[I.method.str.startswith("limma (array")].itertuples():
    f=f"genemap_featmap/featmap/{r.contrast}.tsv.gz"; src=next(x for x in ("D_final/"+f,"research-data/genemap_new/featmap/"+r.contrast+".tsv.gz") if __import__("os").path.exists(x)); m=pd.read_csv(src,sep="\t",dtype=str); d=pd.read_csv(C+r.contrast+".tsv.gz",sep="\t",dtype={"gene":str}).merge(m,left_on="gene",right_on="feature"); assert len(d)>.95*len(m); shutil.copy(src,G+"featmap/")
    L.append(d.assign(contrast=r.contrast,species=r.species,n_stroke=r.n_stroke,n_control=r.n_control)[L[0].columns]); print(r.contrast,len(d),"genes")
X=pd.concat(L); assert set(X.contrast)==set(I.contrast); X.to_csv(G+"LONG.tsv.gz",sep="\t",index=False)
P
