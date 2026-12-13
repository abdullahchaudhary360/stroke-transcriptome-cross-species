# Screening gap found on 6 Dec 2026 and how it was closed (after internal review)

Found while writing v6: of 1,844 identified records only 1,011 have a decision in data/master/MASTER_DATASET_DECISIONS.csv.
Not screened: 615 GEO series from full-text mining (data/lit2data/missed_all_years.csv; 1 of 616 was screened),
176 non-GEO accessions from mining (data/lit2data/non_geo_accessions.csv; 65 of 241 screened), and 38 of the 65 ArrayExpress
studies of the keyword search (data/arrayexpress/arrayexpress_inventory.csv). The old PRISMA note said mined accessions were
carried into screening "only when the source paper named stroke"; that is not true for 85 of the 176 non-GEO records.

Screening done on 6 Dec (title and summary; one reviewer: Claude; needs a human check of the decisions marked CHECK):

| Group | n | Method | Eligible | Unresolved | Not eligible |
|---|---|---|---|---|---|
| Mined GEO series | 615 | rules (eligible species, expression profiling, ischaemic-stroke words, exclusion words) + reading the 24 flagged and the 163 brain-related unflagged titles/summaries | 0 | 0 | 615 |
| ArrayExpress (keyword search) | 38 | read every title and description | 1 (E-MEXP-2547) | 0 | 37 |
| Mined SRA / BioProject / ENA | 113 | traced to GEO with NCBI E-utilities (sample GSM -> GSE); stroke-titled ones without GEO link read at sample level | 1 (PRJNA472446 = SRP148632) | 2 (PRJNA800260, PRJNA861444) | 110 (incl. 14 that are mirrors of GEO series already screened) |
| Mined other archives (China GSA/OMIX, ArrayExpress, Synapse) | 63 | titles of source papers | 0 | 4 (CRA016497, CRA016522, E-MTAB-10985, E-MTAB-1864) | 59 |

Eligible, not analysed (raw data outside GEO; same handling as the 18 eligible non-GEO datasets in NONGEO-SCREEN-2026-11-16.md):
- E-MEXP-2547: mouse, filament MCAO 30 min vs sham, ischaemic hemisphere, 2 and 10 days, wild type and IL-6 knockout (Affymetrix).
- PRJNA472446 (SRP148632): rat, transient focal ischaemia vs sham, subcortex, 12 RNA-seq runs.

Effect on the paper: no registered result changes. Eligible-but-not-analysed non-GEO datasets rise from 18 to 19 (+ up to 6 unresolved). CORRECTION (6 Dec night): PRJNA472446 = SRP148632 was already one of the 18, so only E-MEXP-2547 is new.
They should be added in the planned non-GEO sensitivity analysis (raw reads -> counts -> same pipeline) before submission, or
reported as a limitation. Files: MINED-GEO-PRESCREEN-2026-12-06.csv, ARRAYEXPRESS-UNSCREENED-38-SCREEN-2026-12-06.csv.
