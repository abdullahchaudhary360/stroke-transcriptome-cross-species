"""Paper 1: supplementary tables as plain CSV files, copied or merged from the result tables.  python supp_tables_p1.py <root> -> <root>/supp_tables/"""
import os, sys, shutil
import pandas as pd
R = sys.argv[1]; O = os.path.join(R, "meta_out"); S = os.path.join(R, "supp_tables"); os.makedirs(S, exist_ok=True)
DE = pd.read_csv(os.path.join(R, "de", "DE_INDEX.csv")); DE = DE[DE.status == "ok"]
A = pd.read_csv(os.path.join(R, "meta", "ANALYSIS_SET.csv")).set_index("contrast_id")
cov = pd.read_csv(os.path.join(R, "meta", "DATASET_COVARIATES.csv"), dtype=str).fillna("").set_index("accession")
mt = pd.read_csv(os.path.join(R, "meta", "MODEL_TYPE.csv"), dtype=str).fillna("").set_index("accession")
t = DE[["contrast", "accession", "species", "phase", "n_stroke", "n_control", "method"]].copy()
for c, src in (("tissue", A.tissue_class), ("tissue_or_cell", A.tissue_cell), ("platform", A.platform), ("comparator", A.comparator)): t[c] = t.contrast.map(src)
for c, src in (("sex", cov.sex), ("age_class", cov.age_class), ("stroke_model", mt.model_class), ("occlusion_min", mt.occlusion_min)): t[c] = t.accession.map(src)
t.sort_values(["species", "accession", "contrast"]).to_csv(os.path.join(S, "Table_S1_datasets_and_comparisons.csv"), index=False)
assert len(t) == 229 and t.accession.nunique() == 174, (len(t), t.accession.nunique())
for src, dst in (("CORE_GENES_brain.csv", "Table_S3_core_genes.csv"), ("CORE_PATHWAYS.csv", "Table_S4_hallmark_pathways_exploratory.csv"), ("H4_SPEC.csv", "Table_S5b_drug_target_test_all_definitions.csv"),
                 ("H4_TARGET_GENES.csv", "Table_S5c_drug_target_genes.csv"), ("GENE_RULE_SENSITIVITY.csv", "Table_S6a_gene_rule_sensitivity_exploratory.csv"), ("SENS_SUMMARY.csv", "Table_S6b_sensitivity_runs.csv"),
                 ("CONCORDANCE.csv", "Table_S7_agreement_all_comparisons.csv"), ("METAREG.csv", "Table_S8_meta_regression.csv"), ("DECONV_META.csv", "Table_S9_cell_type_signal.csv"),
                 ("PUBLISHED_GENES_CHECK.csv", "Table_S10_published_shared_genes.csv")):
    shutil.copyfile(os.path.join(O, src), os.path.join(S, dst))
shutil.copyfile(os.path.join(R, "meta", "H4_FINAL.csv"), os.path.join(S, "Table_S5a_drug_list_with_sources.csv"))
C = pd.read_csv(os.path.join(O, "CONCORDANCE.csv")); c = C[C.human.eq("Homo_sapiens|brain|all") & C.animal.str.contains("Mus_|Rattus_")]
print(c[["animal", "k_animal", "raw_spearman"]].round(3).to_string(index=False)); print("SUPP_DONE", len(os.listdir(S)), "files")
