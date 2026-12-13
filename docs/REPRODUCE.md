# Paper 1 - everything needed to reproduce the results without the Windows PC

Cross-species transcriptomics of ischaemic stroke (mouse, rat, macaque, human). OSF registration: osf.io/kmj4n.
Packed on the Windows PC WIN-EUSJ12LTG7T on 6 December 2026, before the PC is switched off.

**In short:** the folder `1 Data archives` holds every file the analysis made or used, except the large raw downloads from GEO.
The large downloads are public: `2 Tools and environment/raw` lists their web addresses and checksums, so they can be downloaded again and checked byte for byte.
Every file in the archives has a SHA-256 checksum, written on the PC before packing.

## 1. What is in `1 Data archives`

| Archive | What it holds | Needed for |
|---|---|---|
| `p1_code_records.tgz` | Every script exactly as run on the PC, job files in the top folder, `meta/` (dataset and comparison tables, drug list, covariates, marker panels), `mapping/` (verified sample-group decisions), `qc/` (QC log, PCA), `review/`, `nongeo/` (non-GEO screen), `figures/` (figure data and icons), `supp_tables/`, software version records `ENV_*` | everything |
| `p1_kit_logs.tgz` | `kit/` (job files, BRETIGEA 1.0.3 package, MODEL_TYPE.csv, drug-list draft) and `logs/` (every run log) | deconvolution, H4 draft, history |
| `p1_annotation.tgz` | Ensembl release 116 gene tables and orthologues (Compara), GEO platform tables (GPL), author id maps | gene mapping, DE from raw |
| `p1_de.tgz` | Differential expression of every comparison (`de/*.tsv.gz`), the exact DE input matrices (`de/expr/`), `DE_INDEX.csv` | all later steps |
| `p1_genemap.tgz` | Genes mapped to human orthologues (`LONG.tsv.gz`, `LONG_HCOP.tsv.gz`) | pooling |
| `p1_extra_runs.tgz` | GSE199819 sensitivity inputs, feature maps for the cell-type layer | sensitivity, deconvolution |
| `p1_results.tgz` | All result tables (`meta_out/`), all sensitivity runs (`sens_*`), exploratory analyses of 6 Dec (`explore6/`, incl. cached network tables and the single-cell input) | the paper |
| `p1_raw_small.tgz` | All raw GEO files under 50 MB (343 files: series matrices, count tables, plus files made on the PC such as pseudobulk tables) | gene mapping, DE from raw |

`ARCHIVES.sha256` (and `ARCHIVES.txt`) give the SHA-256 of each archive; `MANIFEST_<name>.sha256` gives the SHA-256 of every file inside it.

**Not included, on purpose:**
- 26 large raw GEO files (24.6 GB, mostly single-cell RAW.tar). Public; list in `2 Tools and environment/raw/RAW-DOWNLOAD-LIST-big-only.tsv`, checksums in `2 Tools and environment/raw/MANIFEST_not_sent_big_raw_and_compendium.sha256`. Only needed to redo DE from raw for those datasets.
- The HDF5 compendium (1.4 GB): rebuilt by the step `compendium` (below).
- Python environments (rebuilt from the version lists), temporary folders, and an old DE folder from before 16 Nov (superseded; checksums are in the same manifest).

## 2. Check the copy (1 minute)

Mac or Linux, in Terminal:

    cd "1 Data archives"
    shasum -a 256 -c ARCHIVES.sha256

Every line must say `OK`. To check every file inside the archives without unpacking: `for a in p1_*.tgz; do python3 "../2 Tools and environment/verify_tgz_p1.py" "$a" "MANIFEST_${a%.tgz}.sha256"; done`

## 3. Unpack

    mkdir -p ~/p1work/research-data
    for a in p1_code_records p1_annotation p1_de p1_genemap p1_extra_runs p1_results p1_raw_small; do tar -xzf "$a.tgz" -C ~/p1work/research-data; done
    tar -xzf p1_kit_logs.tgz -C ~/p1work
    python3 "../2 Tools and environment/verify_p1.py" ~/p1work/research-data MANIFEST_p1_*.sha256

The last command checks every unpacked file against the PC checksums. It ends with `BAD 0 MISSING 0` for each archive. Ignore the `p1_kit_logs` line in that run; check it with `verify_p1.py ~/p1work MANIFEST_p1_kit_logs.sha256`. About 6 GB of space is needed.

## 4. Set up the software

- Python 3.12.16 with the exact package versions used: `sh "2 Tools and environment/env/setup_python_mac_linux.sh" ~/p1envs` (Windows: `setup_python_windows.ps1`). It makes two environments: `p1` (most steps) and `p1x` (single-cell and network steps).
  On an Intel Mac, two packages used only by the single-cell step (numba, llvmlite) have no Intel builds of the exact versions. The script then uses the last Intel versions, and the single-cell numbers may differ in the last digits.
- R 4.6.2 and Bioconductor 3.23: `Rscript "2 Tools and environment/env/install_R_packages.R"`. The versions on the PC are listed in `env/R-packages-installed.csv`.

## 5. Rebuild every result

    python3 "2 Tools and environment/reproduce_p1.py" ~/p1work --py ~/p1envs/p1/bin/python --pyx ~/p1envs/p1x/bin/python --rscript Rscript

This runs the 43 steps in the order the results were made: QC, gene mapping, pooling, cell-type layer, meta-regression, amendments, 9 sensitivity runs, H4, deconvolution, the exploratory analyses of 6 Dec, all figures and all supplementary tables.
To see the steps, add `--list`. To leave out the slow steps (about 8 hours), add `--no-heavy`. After a failure, restart from that step with `--from <step>`. Each step writes a log to `~/p1work/repro_logs/`.
The step `explore6_b` needs internet (STRING network API).

To check a rebuild against the archived results:

    python3 "2 Tools and environment/compare_p1.py" <archived research-data> ~/p1work/research-data compare.csv

## 6. Going back to the raw data (only if the DE step itself must change)

    python3 "2 Tools and environment/raw/fetch.py" "2 Tools and environment/raw/RAW-DOWNLOAD-LIST-all.tsv" ~/p1work

This downloads everything from GEO into `P1-GEO/` (24.6 GB). The list paths start with `P1-GEO/`, so give the work folder above `research-data` and then move `P1-GEO` into `research-data`. Check the files with `verify_p1.py` and the two manifests (`MANIFEST_p1_raw_small.sha256`, `2 Tools and environment/raw/MANIFEST_not_sent_big_raw_and_compendium.sha256`). GEO sometimes rewrites series-matrix files; a changed checksum then shows it.
Then run `de_p1.py <research-data>` (with `qc_p1.py` and `qc_p1_stage2.py` before it, as described in `HOW-TO-ADD-A-DATASET.md`). The DE inputs actually used are already stored in `de/expr/`, so the later steps never need the raw files.

## 7. The manuscript

`build_ms_p1.py <manuscript.md> <esummary.json> <figure folder> <out.pdf> <clean.md>` builds the PDF and the Word file. Inputs are in the manuscript folder.

## 8. Reproduction test on the PC (6-7 Dec 2026)

See `REPRODUCTION-TEST-REPORT.md` in this folder.
