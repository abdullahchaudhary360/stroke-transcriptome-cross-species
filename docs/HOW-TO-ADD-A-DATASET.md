# Paper 1 pipeline: add a dataset and re-run everything

Everything is driven by three tables and one command. Nothing is edited by hand inside the code.

## 1. Add the dataset (3 table rows)
1. `meta/ANALYSIS_SET.csv`: one row per contrast (contrast_id `GSEnnnn_p1`, accession, species, tissue_class brain/blood, phase acute/subacute/chronic, n, comparator, platform, files_note, data_files).
2. `meta/contrasts_by_phase_gsms.csv`: the stroke and control sample ids (`;`-separated).
3. `meta/sample_sheets/<accession>.tsv`: one row per sample (gsm, title, group, timepoint, tissue, sex, ...).
Put the downloaded files in `P1-GEO/<accession>/`. Non-GEO raw reads: list the runs in `NONGEO-SCREEN-*.csv` and run `nongeo_quant.py` (kallisto, Ensembl cDNA).

Only if needed:
- Column names in the data file that do not contain the GEO title or GSM id: add a `mapping/mapping_<x>.json` entry (`status mapped`, `confidence high`, evidence text).
- Arm corrections / exclusions / paired animal ids / covariates: `mapping/overrides_<x>.json` (`arms`, `exclude`, `individual`, `covariates`).
- Author gene annotation for unusual ids: `annotation/idmap_<accession>.tsv` (feature, symbol).

## 2. New species (e.g. pig)
- Add the species to `ORG`, `CSP` (Ensembl Compara name, e.g. `sus_scrofa`) and `BABELSP` in `genemap_p1.R`, and download its Ensembl GTF into `annotation/` (then `build_idmaps.py`). Orthologues come from Ensembl Compara automatically.
- Add its colour to the species palette in the figure scripts (one line each).

## 3. Run (Windows PC; one command)
`chain_full.cmd` runs, in order:
1. `build_idmaps.py`: Ensembl id tables.
2. `apply_fixes_*.py`: verified corrections written into the source tables.
3. `qc_p1.py`: Gate 1 (labels, arms, sex) and Gate 2 for arrays (intensity, PCA outliers, scale).
4. `drops_from_overrides.py`: verified exclusions.
5. `qc_p1_stage2.py`: Gate 2 for counts and single-cell data.
6. `de_p1.py`: DESeq2 / limma per contrast, QC metrics and the exact input matrices.
7. `genemap_p1.R`: human one-to-one orthologues (Ensembl; HCOP as the sensitivity analysis).
8. `qc_figures_p1.R`: QC overview and PCA atlas.
9. `run_meta_p1.py`: random-effects meta-analysis and cross-species concordance.
10. `build_compendium.py`: one HDF5 file with every dataset, kept separately.

Every step is resumable and writes a log line per contrast. Every decision is recorded in `DEVIATIONS.md` and in the json files, with evidence.

## 4. Checks that must pass before results are used
- The self-tests: `test_limma.py`, `test_stage2_loader.py`, `p1_meta.py --selftest`, and the loader and id-cleaning self-checks.
- The QC figures: no contrast with more than 50% of genes significant without an explanation, and no contrast with fewer than 1,000 genes.
- The concordance driver prints every stratum with its number of datasets. A side with fewer than 2 datasets is descriptive only (registered rule).
