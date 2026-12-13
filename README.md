# Species differences and failed stroke neuroprotection: a preregistered systematic review and meta-analysis of brain transcriptomes

Code, gene-level data and results of the review. Registration: [OSF kmj4n](https://osf.io/kmj4n).

**Main numbers** (174 datasets, 229 stroke-versus-control comparisons, 2,262 samples):

| Result | Value |
|---|---|
| Agreement of pooled mouse / rat brain with human brain (Spearman r) | 0.44 / 0.44 |
| Genes changed robustly in both rodents and measured in human brain | 4,460 |
| of these, same direction in human brain (core genes) | 3,604 (80.8%) |
| The same without human dataset GSE56267 | r 0.35 / 0.34; 74.0% |

## Check the main results (about 5 minutes)
```
python -m venv env && env/bin/pip install numpy pandas scipy
env/bin/python verify_main_results.py
```
The script pools the gene-level data of every brain dataset again (random-effects model, REML, Hartung-Knapp) and compares the result with the published tables. It ends with `ALL CHECKS PASSED`.

## Folders
| Folder | Content |
|---|---|
| `pipeline/` | The pipeline: quality checks, differential expression, gene mapping, meta-analysis, meta-regression, drug-target tests, cell types, Amendments 1 to 3. Run order: `reproduce_p1.py` |
| `checks_and_final_run/` | Corrections after the second screening and the sample-group audit, and the script of the final run (`run_final.sh`) |
| `figure_code/` | Figures 1 to 6 (`build_figs_v11.py`) and S1 to S10 (`supp_figs_v11.py`) |
| `tables_code/` | Values and supplementary tables |
| `search/` | Search strings, scripts and run records (GEO, ArrayExpress, mining of 5,009 papers) |
| `data/mapping/` | Verified sample-group decisions |
| `results/` | Small copy of the analysis folder: dataset lists and sample groups (`meta/`), gene-level results of every comparison (`genemap/LONG_<species>.tsv.gz`), pooled profiles and every result table. The figure scripts run on it |
| `figures/`, `supplementary_tables/` | Final figures and tables |
| `docs/` | Registration documents, dated deviation log (`DEVIATIONS.md`), screening records, list of raw files, how to add a dataset |
| `environment/` | Python and R package versions |

## Draw the figures again
Needs Python 3.11 or newer and matplotlib 3.10 or newer (the Python built into macOS is too old for this step).
```
env/bin/pip install matplotlib pillow
env/bin/python figure_code/build_figs_v11.py results out --amend3 results/amend3_out
```
Figure 1a needs Google Chrome to turn the drawing into a PDF.

## Full run from the archives
The raw data are public (GEO, ArrayExpress; accessions in `supplementary_tables/Table_S1.csv`). The differential-expression table of every comparison is in the Zenodo record (data: https://doi.org/10.5281/zenodo.25167529; archived code: https://doi.org/10.5281/zenodo.25167458). The scripts expect one analysis folder (`research-data`) with `P1-GEO/` (downloads), `annotation/` (Ensembl 116 homologies) and `meta/` (from `results/meta`). Scripts use the date-stamped names of the original run.

## Gene-level data
Columns of `results/genemap/LONG_*.tsv.gz`: comparison, species, human gene symbol (one-to-one orthologue, Ensembl 116), log2 fold change (stroke minus control), standard error, p-value, mean expression, number of stroke and control samples.

## Third-party resources
Ensembl Compara 116, MSigDB Hallmark 2020 (CC BY 4.0), BRETIGEA markers (McKenzie et al. 2018), ChEMBL 37 (CC BY-SA 3.0), IUPHAR/BPS Guide to PHARMACOLOGY, CollecTRI and PROGENy through OmniPath, STRING 12, TimeTree, PhyloPic silhouettes. Each keeps its own licence.

## Use of AI
Code and first-pass screening were prepared with AI assistance (Claude, Anthropic) and checked by the authors; see the article.

## Licence
Code: MIT. Tables and figures: CC BY 4.0.
