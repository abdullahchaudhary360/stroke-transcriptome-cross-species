"""Paper 1 - EXPLORATORY (added after internal review, 6 Dec 2026; not registered). Which cells make the core stroke genes?
   python explore6_c_p1.py <root>     (env p1x: scanpy, leidenalg)  ->  <root>/explore6/C_SC_*.csv, figures
Public mouse scRNA-seq of the ischaemic brain, GSE174574 (C57BL/6, 24 h after MCAO vs sham, 3 + 3 mice; PMID 34496660).
Note: GSE174574 is also one of the 94 mouse brain datasets in the meta-analysis (as pseudobulk), so this is a look inside one
of the inputs, not independent validation. Steps: QC -> clustering -> cell types from canonical markers -> per cell type mean
expression of the core genes (human symbols mapped to mouse by case, one-to-one names only) -> per gene, split of the MCAO vs
sham change into a part due to changed cell proportions ('composition') and a part due to change inside cell types."""
import os, sys, tarfile, gzip, json
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
import scanpy as sc, anndata as ad
R = sys.argv[1]; O = os.path.join(R, "explore6"); W = os.path.join(O, "sc_gse174574"); os.makedirs(W, exist_ok=True)
sc.settings.figdir = O; sc.settings.verbosity = 1
tar = os.path.join(R, "P1-GEO", "GSE174574", "GSE174574_RAW.tar")
if not os.path.exists(os.path.join(W, "GSM5319992_MCAO3_matrix.mtx.gz")):
    with tarfile.open(tar) as t: t.extractall(W, filter="data")
ads = []
for gsm, nm in [("GSM5319987", "sham1"), ("GSM5319988", "sham2"), ("GSM5319989", "sham3"), ("GSM5319990", "MCAO1"), ("GSM5319991", "MCAO2"), ("GSM5319992", "MCAO3")]:
    f = lambda k: os.path.join(W, f"{gsm}_{nm}_{k}")
    X = scipy.io.mmread(f("matrix.mtx.gz")).T.tocsr().astype(np.float32)
    genes = pd.read_csv(f("genes.tsv.gz"), sep="\t", header=None); bc = pd.read_csv(f("barcodes.tsv.gz"), sep="\t", header=None)[0]
    a = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index((nm + "_" + bc.astype(str)).to_numpy(), name=None)), var=pd.DataFrame(index=genes[1].astype(str).values))
    a.var_names_make_unique(); a.obs["sample"] = nm; a.obs["group"] = "MCAO" if nm.startswith("MCAO") else "sham"; ads.append(a)
A = ad.concat(ads, join="inner"); A.obs_names_make_unique()
A.var["mt"] = A.var_names.str.startswith("mt-"); sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
n0 = A.n_obs; sc.pp.filter_cells(A, min_genes=200); A = A[(A.obs.pct_counts_mt < 20) & (A.obs.n_genes_by_counts < 6000)].copy(); sc.pp.filter_genes(A, min_cells=3)
A.layers["counts"] = A.X.copy(); sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
sc.pp.highly_variable_genes(A, n_top_genes=2000, flavor="seurat", batch_key="sample"); sc.tl.pca(A, n_comps=30, mask_var="highly_variable")
sc.pp.neighbors(A, n_pcs=30); sc.tl.leiden(A, resolution=1.0, flavor="igraph", n_iterations=2, key_added="cluster"); sc.tl.umap(A)
MK = {"Microglia": "P2ry12 Tmem119 Cx3cr1 Sall1 Hexb Siglech", "Macrophage/monocyte": "Ms4a7 Ccr2 Ly6c2 Lyz2 Mrc1 F13a1 Plac8",
      "Neutrophil": "S100a8 S100a9 Retnlg Ngp Camp Ltf", "T/NK cell": "Cd3e Cd3g Nkg7 Gzma Trbc2", "B cell": "Cd79a Cd79b Ms4a1 Cd19",
      "Dendritic cell": "Cd209a Flt3 Xcr1 Ccr7", "Endothelial": "Cldn5 Flt1 Pecam1 Ly6a Cdh5", "Pericyte/SMC": "Pdgfrb Kcnj8 Rgs5 Acta2 Myh11 Vtn",
      "Fibroblast": "Dcn Col1a2 Pdgfra Lum", "Astrocyte": "Aqp4 Gja1 Aldh1l1 Slc1a3 Gfap Slc1a2", "Oligodendrocyte": "Mbp Plp1 Mog Mobp Cldn11",
      "OPC": "Cspg4 Olig1 Vcan Pdgfra Matn4", "Neuron": "Snap25 Syt1 Rbfox3 Stmn2 Gap43 Tubb3", "Ependymal/choroid": "Foxj1 Ttr Kl Ccdc153"}
for k, v in MK.items(): sc.tl.score_genes(A, [g for g in v.split() if g in A.var_names], score_name="s_" + k, random_state=0)
S = A.obs.groupby("cluster", observed=True)[["s_" + k for k in MK]].mean(); lab = S.idxmax(1).str[2:]
# Hand check of the automatic labels (6 Dec 2026) against each cluster's top genes (C_SC_CLUSTER_TOP_GENES.csv): the marker-score
# argmax mislabelled clusters 4 (Cd74/H2-Aa/H2-Ab1), 7 (Cd14/Lilrb4a/Cd63/Ctsb), 11 (Mrc1/Pf4/Ms4a7) and the choroid/ependymal/erythrocyte groups.
# Applied only if every cluster has the cell count seen in that run (same data, same seeds); otherwise the automatic labels stay and a warning is written.
EXPECT = {0: 8016, 3: 1725, 4: 663, 7: 2161, 11: 235, 18: 312, 21: 699, 29: 65, 33: 402}
HAND = {**{c: "Endothelial" for c in (0, 1, 2, 16, 24, 31, 32)}, 3: "Macrophage/monocyte", 13: "Macrophage/monocyte", 11: "Border-associated macrophage",
        4: "MHC-II+ antigen-presenting", 7: "Activated myeloid (Cd14+ Lilrb4a+)", **{c: "Microglia" for c in (8, 9, 14)}, **{c: "Astrocyte" for c in (5, 22, 26)},
        6: "Ependymal", **{c: "Choroid plexus" for c in (15, 17, 25, 27)}, **{c: "Oligodendrocyte" for c in (10, 20)}, **{c: "Pericyte/SMC" for c in (12, 19, 23, 30)},
        18: "Lymphocyte (low confidence)", 21: "Neutrophil", 28: "Other (Npy+ Fabp7+)", 29: "Erythrocyte", 33: "Fibroblast"}
vc = A.obs.cluster.astype(int).value_counts()
hand_ok = all(vc.get(c, -1) == n for c, n in EXPECT.items()) and set(vc.index) == set(HAND)
A.obs["cell_type"] = (A.obs.cluster.astype(int).map(HAND) if hand_ok else A.obs.cluster.map(lab)).astype(str)
if not hand_ok: print("WARNING: clusters differ from the hand-checked run; automatic labels kept")
sc.tl.rank_genes_groups(A, "cluster", method="wilcoxon"); top = sc.get.rank_genes_groups_df(A, None).groupby("group", observed=True).head(8)
top.to_csv(os.path.join(O, "C_SC_CLUSTER_TOP_GENES.csv"), index=False); S.assign(label=lab, n_cells=A.obs.cluster.value_counts()).to_csv(os.path.join(O, "C_SC_CLUSTER_SCORES.csv"))
# composition
comp = pd.crosstab(A.obs["sample"], A.obs.cell_type, normalize="index") * 100; comp.to_csv(os.path.join(O, "C_SC_COMPOSITION.csv"))
cg = comp.groupby(comp.index.str.startswith("MCAO")).mean().T; cg.columns = ["sham_pct", "MCAO_pct"]; cg.to_csv(os.path.join(O, "C_SC_COMPOSITION_SUMMARY.csv"))
# pseudobulk CPM per sample x cell type and per sample
C = A.layers["counts"]; types = sorted(A.obs.cell_type.unique()); samples = sorted(A.obs["sample"].unique())
def cpm(mask):
    s = np.asarray(C[mask].sum(0)).ravel(); return s / max(s.sum(), 1) * 1e6
PB = {(s, t): cpm(((A.obs["sample"] == s) & (A.obs.cell_type == t)).to_numpy()) for s in samples for t in types if ((A.obs["sample"] == s) & (A.obs.cell_type == t)).sum() >= 10}
TOT = {s: cpm((A.obs["sample"] == s).to_numpy()) for s in samples}
genes = A.var_names
CG = pd.read_csv(os.path.join(R, "meta_out", "CORE_GENES_brain.csv")); CG["mouse"] = CG.gene.str.capitalize(); CG = CG[CG.mouse.isin(genes)]
gi = pd.Series(np.arange(len(genes)), index=genes)
mean_type = pd.DataFrame({t: np.mean([PB[(s, t)] for s in samples if (s, t) in PB], 0) for t in types}, index=genes)
mean_type.loc[CG.mouse].to_csv(os.path.join(O, "C_SC_CORE_GENE_MEAN_CPM_BY_TYPE.csv"))
big = [t for t in types if (A.obs.cell_type == t).sum() >= 500]  # small groups give unstable pseudobulk means
CG["top_cell_type"] = mean_type.loc[CG.mouse, big].idxmax(1).to_numpy()
expr = (mean_type[big].max(1) > 1); bg_top = mean_type.loc[expr, big].idxmax(1).value_counts(normalize=True) * 100
TT = pd.concat({"core up": CG[CG.direction == "up"].top_cell_type.value_counts(normalize=True) * 100, "core down": CG[CG.direction == "down"].top_cell_type.value_counts(normalize=True) * 100,
                "all expressed genes": bg_top}, axis=1).fillna(0).round(1); TT.to_csv(os.path.join(O, "C_SC_TOP_CELL_TYPE.csv"))
# decomposition of the MCAO-vs-sham change per gene
sh = [s for s in samples if s.startswith("sham")]; mc = [s for s in samples if s.startswith("MCAO")]
prop = {g: pd.crosstab(A.obs["sample"], A.obs.cell_type, normalize="index").loc[grp].mean() for g, grp in (("sham", sh), ("MCAO", mc))}
def type_mean(grp): return pd.DataFrame({t: np.mean([PB[(s, t)] for s in grp if (s, t) in PB], 0) if any((s, t) in PB for s in grp) else np.zeros(len(genes)) for t in types}, index=genes)
E_sh, E_mc = type_mean(sh), type_mean(mc)
tot_sh, tot_mc = np.mean([TOT[s] for s in sh], 0), np.mean([TOT[s] for s in mc], 0)
# composition-only: sham expression per type weighted by MCAO proportions (reads weighted by type share), renormalised as CPM
umi = A.obs[A.obs["sample"].isin(sh)].groupby("cell_type").total_counts.mean()  # reads per cell differ by type: weight by read share
def mix(E, p):
    w = (p * umi.reindex(p.index)).reindex(E.columns).fillna(0); v = (E * w).sum(1); return v / v.sum() * 1e6
comp_only = mix(E_sh, prop["MCAO"]); base = mix(E_sh, prop["sham"])
D = pd.DataFrame({"total_log2fc": np.log2((tot_mc + 1) / (tot_sh + 1)), "composition_log2fc": np.log2((comp_only + 1) / (base + 1))}, index=genes)
D["within_type_log2fc"] = D.total_log2fc - D.composition_log2fc
DC = D.loc[CG.mouse].assign(direction=CG.direction.values, human_gene=CG.gene.values, top_cell_type=CG.top_cell_type.values)
DC.to_csv(os.path.join(O, "C_SC_CORE_DECOMPOSITION.csv"))
sig = DC[(DC.total_log2fc.abs() > 0.5)]
dec = pd.DataFrame({d_: dict(n=len(d), median_total=d.total_log2fc.median(), median_composition=d.composition_log2fc.median(), median_within=d.within_type_log2fc.median(),
                              pct_mostly_composition=float(np.mean(np.abs(d.composition_log2fc) > np.abs(d.within_type_log2fc)) * 100),
                              pct_same_sign_as_bulk_meta=float(np.mean(np.sign(d.total_log2fc) == (1 if d_ == "up" else -1)) * 100))
                    for d_, d in sig.groupby("direction")}).T
dec.to_csv(os.path.join(O, "C_SC_DECOMPOSITION_SUMMARY.csv"))
G8 = ["Timp1", "Lcn2", "Atf3", "Maff", "Cebpa", "Myc", "Relb", "Cd44"]
within = pd.DataFrame({t: np.log2((E_mc[t] + 1) / (E_sh[t] + 1)) for t in types}, index=genes)
pd.concat({"mean_cpm_all": mean_type.reindex(G8), "within_type_log2fc_MCAO_vs_sham": within.reindex(G8)}, axis=1).to_csv(os.path.join(O, "C_SC_EIGHT_GENES.csv"))
D.reindex(G8).to_csv(os.path.join(O, "C_SC_EIGHT_GENES_DECOMPOSITION.csv"))
# reactive astrocyte score inside astrocytes
ra = [g for g in "Lcn2 Steap4 S1pr3 Timp1 Hspb1 Cxcl10 Cd44 Osmr Cp Serpina3n Aspg Vim Gfap".split() if g in A.var_names]
sc.tl.score_genes(A, ra, score_name="pan_reactive", random_state=0)
ast = A.obs[A.obs.cell_type == "Astrocyte"].groupby("sample").pan_reactive.mean(); ast.to_csv(os.path.join(O, "C_SC_ASTRO_REACTIVE_BY_SAMPLE.csv"))
# figures
sc.pl.umap(A, color=["cell_type", "group"], wspace=0.5, show=False, save="_C_SC_umap.pdf")
sc.pl.dotplot(A, G8, groupby="cell_type", standard_scale="var", show=False, save="_C_SC_eight_genes.pdf")
summ = dict(hand_labels_applied=bool(hand_ok), cells_before_qc=int(n0), cells_after_qc=int(A.n_obs), n_clusters=int(A.obs.cluster.nunique()), cell_types=A.obs.cell_type.value_counts().to_dict(),
            composition=cg.round(2).to_dict(), core_genes_mapped=int(len(CG)), top_cell_type=TT.to_dict(), decomposition=dec.round(3).to_dict(),
            astro_reactive_score=ast.round(3).to_dict(), eight_genes_top_type=mean_type.reindex(G8)[big].idxmax(1).to_dict(), types_used_for_top=big,
            versions=dict(scanpy=sc.__version__, anndata=ad.__version__))
json.dump(summ, open(os.path.join(O, "EXPLORE6_C_SUMMARY.json"), "w"), indent=1, default=str); print(json.dumps(summ, indent=1, default=str)); print("EXPLORE6_C_END")
