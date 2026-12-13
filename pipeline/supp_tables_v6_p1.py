"""Paper 1 - supplementary tables S12-S14 (added 6 Dec 2026 for manuscript v6).
   python supp_tables_v6_p1.py <root>   ->  <root>/supp_tables/S12_*.csv, S13_*.csv, S14_*.csv"""
import pandas as pd, os, sys, numpy as np
R=sys.argv[1].rstrip("/\\")+"/"; O=R+'supp_tables/'; os.makedirs(O,exist_ok=True)
q=pd.read_csv(R+'qc/QC_LOG.csv'); q=q[q.result.astype(str).str.contains('review_exclusion') | q.check.astype(str).str.contains('review_exclusion') | q.gate.astype(str).str.contains('review')]
q.to_csv(O+'S12_removed_comparisons_quality_review.csv',index=False); print('S12 rows',len(q), q.columns.tolist()); print(q.head(3).to_string())
m=pd.read_csv(R+'meta/MARKERS_McKenzie2018_BRETIGEA103_top50.tsv',sep='\t'); m.to_csv(O+'S13_cell_type_marker_genes_BRETIGEA_top50.csv',index=False); print('S13',m.cell_class.value_counts().to_dict())
c=pd.read_csv(R+'meta_out/CORE_GENES_brain.csv'); f=c[c.tier=='four species'].copy()
f['rodent_mean_abs_log2fc']=f[['mouse_log2fc','rat_log2fc']].abs().mean(axis=1); f=f.sort_values('rodent_mean_abs_log2fc',ascending=False)
f.insert(0,'rank',np.arange(1,len(f)+1)); f.to_csv(O+'S14_four_species_core_genes_ranked.csv',index=False)
print('S14',len(f), f.groupby('direction').head(5)[['rank','gene','direction','mouse_log2fc','rat_log2fc','human_log2fc','macaque_log2fc']].round(2).to_string(index=False))
# S1: original publication of every dataset (GEO-linked PubMed IDs, fetched 6 Dec 2026 into meta/GSE_PUBLICATIONS.csv; 40 of 152 series have none linked)
pf=R+'meta/GSE_PUBLICATIONS.csv'; s1=O+'Table_S1_datasets_and_comparisons.csv'
if os.path.exists(pf) and os.path.exists(s1):
    t=pd.read_csv(s1); t=t.drop(columns=[c for c in ('pmids','original_publication') if c in t.columns])
    t=t.merge(pd.read_csv(pf,dtype=str),on='accession',how='left'); t.to_csv(s1,index=False); print('S1 publications added:',int(t.pmids.notna().sum()),'of',len(t),'comparisons')
# S15: results of the exploratory analyses added after internal review (6 Dec 2026), one sheet per table, from explore6/
X=R+'explore6/'; S15=[('README',None),('1_within_species_pairs','A_PAIRWISE_SUMMARY'),('1_three_dataset_subsets','A_SUBSET_SUMMARY'),
 ('2_model_dataset_level','B_MODEL_DATASET_LEVEL'),('2_model_pooled','B_MODEL_POOLED_PROFILES'),('3_recovery_phase_classes','C2_PHASE_CLASS_ENRICHMENT'),
 ('3_recovery_phase_genes','C2_PHASE_GENE_CLASSES'),('3_marker_and_set_trajectories','C_TRAJECTORIES'),('4_pathways_PROGENy','B_PROGENY_POOLED'),('4_pathways_per_dataset','B_PROGENY_BY_STRATUM'),('4_regulators_shared_rodent','B_TF_SHARED_RODENT'),
 ('4_network_hubs_STRING','B_STRING_HUBS'),('5_singlecell_composition','C_SC_COMPOSITION_SUMMARY'),('5_singlecell_decomposition','C_SC_DECOMPOSITION_SUMMARY'),
 ('5_singlecell_top_cell_type','C_SC_TOP_CELL_TYPE'),('5_singlecell_eight_genes','C_SC_EIGHT_GENES'),('6_reactive_astrocytes','D_REACTIVE_ASTROCYTES'),
 ('7_drug_target_summary','E_DRUG_TARGET_SUMMARY'),('7_targets_opposite_in_human','E_TARGETS_RODENT_ROBUST_HUMAN_OPPOSITE')]
if os.path.isdir(X):
    readme=pd.DataFrame({'sheet':[s for s,_ in S15[1:]],'source_file':[f+'.csv' for _,f in S15[1:]]})
    readme.insert(0,'note','Exploratory, added after internal review on 6 Dec 2026; not registered. Scripts explore6_a/b/c/c2_p1.py.')
    with pd.ExcelWriter(O+'Table_S15_exploratory_results.xlsx') as w:
        readme.to_excel(w,sheet_name='README',index=False)
        for s,f in S15[1:]: pd.read_csv(X+f+'.csv').to_excel(w,sheet_name=s[:31],index=False)
    print('S15 sheets',len(S15))
