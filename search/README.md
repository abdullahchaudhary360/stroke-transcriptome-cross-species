# Search and screening inputs (Paper 1)

How the 1,844 records were found (Methods, "Search"; Supplementary Fig. S8).

| Step | Script | Record of the run |
|---|---|---|
| GEO search (registered string and date) | `scripts/geo_inventory.py` | `records/geo_search_record.json`, `records/geo_inventory.csv` (922 series) |
| ArrayExpress search | `scripts/arrayexpress_inventory.py` | `records/arrayexpress_inventory.csv` (65 studies) |
| Mining of 5,009 stroke papers for accessions | `scripts/get_papers.py`, `scripts/papers_to_datasets.py`, `scripts/lit2data_pmc_batch.py`, `scripts/merge_lit2data.py`, `scripts/merge_lit2data_all.py` | `records/summary_all_years.json`, `records/missed_all_years.csv`, `records/missed_by_keyword_search.csv` (GEO), `records/non_geo_accessions.csv` (other archives) |
| Details of non-GEO accessions | `scripts/nongeo_enrich.py` | (used for the screen in Supplementary Table S11) |
| Decision table and sample labels | `scripts/build_master.py`, `scripts/sample_labels.py` | `data/meta`, Supplementary Table S11 |

The scripts call the public NCBI E-utilities, ArrayExpress/BioStudies and Europe PMC APIs; re-running them today gives more records than on the search date, because the archives keep growing. The decision for every record is in Supplementary Table S11.
