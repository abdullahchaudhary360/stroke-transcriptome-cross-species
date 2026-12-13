# Deviations from the registered protocol (v1.0, OSF https://osf.io/kmj4n)

Each entry: date, what changed, why. Applications of the registered rules (e.g. excluding a dataset with no valid comparator) are not deviations and are recorded in `data/research-data/master/handcheck/` instead.

## 2026-11-11: GSE234865 analysed with stroke samples deposited in GSE141972
- **What:** the contrast for GSE234865 (mouse microglia, 3 d after tMCAO, ipsilateral hemisphere) uses 3 WT stroke microglia samples (GSM4217272-4) that are deposited in GSE141972, against the 2 sham samples deposited in GSE234865.
- **Why:** the GSE234865 series design itself lists these GSMs as re-used samples and states the animals share the genetic background "for comparison purposes". We therefore treat it as one author-defined experiment, not as merging data across datasets (protocol s9 item 1). Because stroke and sham were sequenced in different years, the contrast is flagged for batch and scored as a non-ideal comparator in the quality score (s8), so the high-quality-only sensitivity analysis shows its influence.
- **Status:** proposed by Claude, to be confirmed by the two reviewers before download.

## 2026-11-16 — QC stage 1 (pipeline/qc_p1.py, run on the PC; log research-data\qc\QC_LOG.csv)
- Gate 1 on all 236 contrasts: 231 pass; 4 hand-defined contrasts (GSE5902, GSE234865, GSE303321, GSE339378) need GSM lists set by hand; GSE63 (no series matrix) — 6 arm GSMs not found in its RAW tar names → check by hand.
- Gate 2 on 60 array contrasts with usable series-matrix values: 8 samples removed by the registered PCA rule (>3 SD on PC1/PC2); 17 intensity flags noted (not a registered removal rule).
- Added check (method safeguard, not a change of the registered rules): if sample medians differ by >1 log2 unit, the matrix mixes normalisations (seen in GSE196266) → no outlier removal on mixed scales; re-normalise from raw files in stage 2 (4 contrasts).
- 2 multi-platform contrasts (GSE17929, GSE331241) lack enough shared probes → per-platform handling in stage 2; GSE16561 series matrix has no complete probe rows → stage 2 from supplementary files.
- Stage 2 pending: 164 contrasts (RNA-seq counts / RAW tars / single-cell) and the sex-gene check (needs GPL probe annotation for arrays).
- Code bugs found and fixed during self-checking before any result was used: gate-2 condition index; "mixed" pooled-sex label read as male; multi-platform probe alignment.

## Planned main figures (16 Nov): 1 workflow · 2 dataset landscape (species × tissue × phase, PRISMA) · 3 QC summary · 4 human-vs-model concordance matrix (H1) · 5 primate-vs-rodent and phase-matching forest plots (H2, H3) · 6 conserved genes/pathways + drug-repurposing and genetics triangulation.
- 2026-11-16 Hand-mapping (reviewer A): GSE154098_p1 stroke arm appears to include 3 Panax notoginseng-treated rats → Gate 1 sample-sheet error to correct before analysis; GSE142152 GEO swaps manuscript IDs 6/23 between iM1/cM1 (use unpaired only); ipsilateral-vs-contralateral arms (GSE122345, GSE142152, GSE175504, GSE234052) need animal identity for paired analysis; GSE225948_p3 pools young and aged animals.
- 2026-11-16 Hand-mapping (reviewer B): arms of GSE332910 mix ATAC and RNA GSMs; CMO (GSE254162) and HTO (GSE240368) multiplexed libraries are listed as separate samples → sample sheets must keep one RNA library per animal (fix in build_sample_sheets before analysis); GSE294912 animal A3 ipsi/contra swapped between GEO and file → unresolved; GSE237227 has a raw-count file the analysis set missed (switch to it).
- Loader fixes found by the reviewers: '#'-prefixed headers, header one field short (first sample became the index), '.xls.gz' that are plain text, 2-row FPKM/COUNTS headers (GSE226897, medium → human check).
- 2026-11-16 QC status after stages 2a–2e + reviewer mappings: 184/236 contrasts pass both gates; 13 samples removed (registered PCA/sex rules); remaining 52 await human review (medium mappings 9, unresolved 13, DE-only files 5, combined single-cell 7, re-normalise 5, hand-defined 4, other failures incl. 6 high mappings with format issues).
- 2026-11-16 Corrections found while self-checking against the protocol (§9.0/§9.1): (a) paired contralateral designs must block on the individual — the first DESeq2 run (11 paired contrasts) did not; re-run with design ~individual + group (individual from sample titles with side words removed; contrasts where individuals cannot be identified go to hand-check). (b) Single-cell must be pseudobulk per sample AND cell type — the all-cell pseudobulk (9 contrasts) is interim only and will be replaced after cell-type annotation. (c) limma (inmoose) has no Windows build → array/normalised-table contrasts run under WSL/Linux with the same registered method (no substitution).
- 2026-11-16 Datasets whose supplementary files hold only DE results or group-level values (GSE114652, GSE165384, GSE221379, GSE270958, GSE311867, GSE335736): no per-sample values → cannot do within-dataset DE (§9.1). Excluded from the primary analysis with this reason; raw-read (SRA) reprocessing is a possible sensitivity analysis, not planned now.
- 2026-11-16 Paired (contralateral) designs: GEO rarely states which contralateral sample belongs to which animal (e.g. "infarct_rep1" vs "contra_rep1" is not stated to be one animal). Rule: block on the individual only when identity is explicit in the sample metadata (4 contrasts so far); otherwise analyse unpaired (ignores within-animal correlation → wider SE, conservative) and flag the contrast; a sensitivity analysis will exclude all unpaired-paired contrasts. No pairing by replicate number or order.

## 2026-11-16 — Verification of contested mappings (pipeline/mapping/verification_2026-11-16.json)
Main new evidence: the fastq file names the submitters deposited in SRA under each GSM (NCBI efetch db=sra), plus downloaded file headers and GEO SOFT records. Arm changes below apply the registered rules (§9: vehicle-only arms, matched comparator, one stratum per contrast, ≥2 per arm, block paired designs on the animal). They are not changes to the protocol.
- 2026-11-16 GSE142152_p1 — **excluded.** iM1/cM1 files hold only pre-selected gene subsets (263 and 417 genes, about 19 shared), so a genome-wide ipsi-vs-contra test is impossible. Re-quantifying the SRA reads is a possible later sensitivity analysis.
- 2026-11-16 GSE171097_p1 — **kept.** SRA fastq names (Blood_M1_S6 = "tMCAO blood 1", Blood_S1_S12 = "sham blood 1") confirm M = tMCAO, S = sham.
- 2026-11-16 GSE194326_p2 — **kept, modified.** Dropped GSM5833520 (Nacl_1, a separate HDAC3 experiment/file). Now 2 vs 2 (PTS+RS vs RS) from one file. Restraint-stress comparator is scored as non-ideal.
- 2026-11-16 GSE226897_p1 — **kept.** Counts are the COUNTS block (header row 2, 0-based cols CK1-3 = 16-18, M1/M3/M6 = 26-28). Codes are confirmed by SRA fastq names.
- 2026-11-16 GSE261613_p1 — **kept, modified.** Kept PT-Vector vs Sham-Vector (3 vs 3) and dropped the circSCMH1-treated groups. Codes are confirmed by SRA. GEO 'treatment' field mislabels shams.
- 2026-11-16 GSE265949_p1 — **kept.** SRA fastq names WTMCAO*/WTSham* sit under the GEO 'CTRL' GSMs.
- 2026-11-16 GSE287142_p1 — **kept, modified.** Dropped young controls (YV1-3), so the comparator is age-matched aged vehicle (AV1-3 vs StrAV1-3). Codes are confirmed by SRA.
- 2026-11-16 GSE332910_p1/_p2 — **kept, modified.** RNA GSMs only; ATAC GSMs from the same multiome nuclei were dropped. p1 = 0 h + 24 h (acute, 6) vs sham 3. p2 = 7 d + 14 d (subacute, 6) vs sham 3. Combining same-phase time points follows the registered rule.
- 2026-11-16 GSE154098_p1 — **kept, modified.** 2 vs 3: MCAO 3B, 6B vs sham 4B, 5B, 9A. Dropped the 3 Panax notoginseng-treated rats (an intervention, not a stroke arm) and MCAO 7A, whose column (DSZ_7A vs NJY_7A) is ambiguous. FPKM only.
- 2026-11-16 GSE175504_p1 — **kept, paired.** SRA fastq names give the animal per GSM (rep1 = 231, rep2 = 233, rep3 = 276), so the analysis blocks on the animal.
- 2026-11-16 GSE199066_p1 — **kept, modified.** GSM5963668 [LS3] = column LS4 (SRA fastq …-LS4_combined). The arm is restricted to MCAO (LS1, LS2, LS4) vs LN1-3, because the original arm pooled MCAO with endothelin-1 pontine infarction, a different model stratum. Flags: assigning LN as the MCAO sham rests on the submitter's L/P code; LS and LN were sequenced in different runs; the region is not stated. Scored as non-ideal, with a sensitivity analysis against all 6 shams.
- 2026-11-16 GSE211253_p1 — **excluded.** GEO has 4 controls but the matrix has 3 Sham columns, with no record of which is missing. Model→MCAO matches only by number. SRA re-quantification is a possible later sensitivity analysis.
- 2026-11-16 GSE254162_p1-p3 — **excluded.** Each time point is one capture pooled from 1 male + 1 female mouse, with CMO tags marking regions, not animals. That gives n = 1 per arm. Splitting nuclei by sex genes is noted as an unvalidated option and not used.
- 2026-11-16 GSE263986_p1-p4 — **kept.** SRA shows L = white matter, M = cortex, S = uninjured, b = input, ip = IP. p3/p4 (input) are unchanged. p1/p2 (IP) are **modified** to the zones 1-3 IP cohort (3) vs uninjured IP (5). The 25 zone-specific samples per region are laser-captured zones that probably come from the same animals, so they cannot be pooled as independent replicates.
- 2026-11-16 GSE268505_p1 — **kept.** SRA fastq names under GSM S4/S5/S6 are tMCAO-1/2/3, so the link is explicit and not by order. FPKM only, because raw counts were not deposited.
- 2026-11-16 GSE294912_p1 — **kept, modified, paired.** Dropped animal A3, whose ipsi/contra labels conflict between GEO/SRA and the count file. A2, A4 and B1 (vehicle) agree in all three sources and are analysed as ~animal + side. The loader must read the first field as gene IDs, because the header is one field short.
- 2026-11-16 Abdullah (first reviewer) approved: 15 contested contrasts kept (verified via SRA fastq names/GEO SOFT/file headers; arms modified where needed), 7 excluded (GSE142152_p1, GSE211253_p1, GSE254162_p1–p3, plus GSE199066_p1 [inferred comparator + batch confounded] and GSE194326_p2 [all animals stressed = comorbidity → secondary only]). Files: pipeline/mapping/verification_2026-11-16.json, verified_overrides.json.

### 2026-11-16 — blocked-contrast pass (loader audit + GEO records)
- **Loader bug found and fixed (affects results already reported).** For per-sample files inside RAW tars, the stage-2 loader took the *first numeric column*. That column was not the counts for: GSE270766_p1/p2/p4 (kallisto: took `length`), GSE99206_p1 (RSEM: took `length`), GSE112348_p1 (GTF transcript files: took genome coordinates), GSE197731_p1 (per-sample cell × gene table: took one cell), GSE286075_p1 (STAR ReadsPerGene: summary rows N_* kept, unstranded column taken without a strand check). Headerless count files (GSE137482_p1, GSE220042_p1, GSE233811_p1/p2, GSE236006_p1, GSE173544_p1, GSE173714_p1) lost their first gene. **All 14 are reset to stage-2 QC and DE** (`reset_p1_20261116.py`; old DE tables kept as `*.prefix-20261116`, not used). Fix in `qc_p1_stage2.py`: count column chosen **by name** (expected_count / est_counts / NumReads / count(s) / RawCount / matchCounts / reads / "Expression value"); RSEM/kallisto/salmon estimated counts rounded, as tximport does for DESeq2; STAR strand column chosen by the forward/reverse ratio (>3×) or unstranded when ≈1, otherwise FAIL; cell-barcode tables summed to pseudobulk; GTF/annotation files rejected; any other multi-column file = FAIL (never positional). Synthetic self-test: `pipeline/test_stage2_loader.py`.
- **Loader:** nested per-sample tars (GSE332910), 10x HDF5 (GSE247102) and per-sample mtx triplets (GSE345807) now read per GSM prefix; gene-ID column found when it is last (GSE283465); repeated header blocks named `M1`, `M1.1` (GSE226897: COUNTS block = `.1`, mapping updated, same columns 16–18/26–28 as approved).
- GSE225110_p4 — **kept, modified.** GSM7039584's GEO file contains only gene_id and transcript_id, no values → sample removed (11 vs 10).
- GSE311867_p1 — **arm corrected.** GSM9333688–90 are `mmpp1-3` (stroke + MMPP treatment) → removed; stroke1–3 vs sham1–3.
- GSE17929_p1 — **excluded.** Two rat arrays without shared probes (GPL85 / GPL341); each platform has 1 sham (< registered n ≥ 2).
- GSE234865_p1 — **excluded.** Series holds only the 2 shams; the stroke arm is in GSE141972 → group = series (batch), fully confounded.
- GSE86941_p2 — **excluded.** GEO cell-fraction and time labels contradict titles (Mg3 = CD45high, MO3 = CD45low, 7D samples labelled "24h MCAO"); stroke arm mixes microglia and monocytes and two time points.
- **Still blocked, with reason:** GSE5902_p1 (two-colour log-ratio arrays, two platforms GPL4356/4357 and dye orientation differs for GSM137270 → needs a dedicated one-sample limma step, not GSM arms); GSE303321_p1 (GEO says "mcao left"/"mcao right" for the same 4 WT mice but never which side was occluded → ipsilateral unknown from GEO); GSE339378_p1 (split-pool sublibraries mix animals; needs per-well demultiplexing from sample-list.txt); GSE240368_p1 (Seurat .rds only, needs R; arms wrongly list HTO libraries as separate samples — must be redefined by hashtag); GSE63_p1 and GSE331241_p1 (GEO lists all GSMs on one platform each — our series-matrix read disagrees; recheck the downloaded files on the PC).
- 2026-11-16 limma implementation: WSL could not start on the analysis PC (Virtual Machine Platform off), so the registered limma step now runs in the reference implementation, Bioconductor limma 3.68.5 (R 4.6.2, Bioconductor 3.23), called from de_p1.py via Rscript (pipeline/limma_de.R) instead of the Python port inmoose. Same model (lmFit + eBayes, moderated t; paired designs block on the individual with duplicateCorrelation, as registered). Synthetic self-check (pipeline/test_limma.py): 50/50 planted effects recovered, null FDR<5% rate 0.0005, paired and unpaired. Method unchanged; implementation is the original.

## 2026-11-16 (c) DE QC review of implausible results
- Trigger: 7 contrasts with >50% genes FDR<0.05 or <1,000 genes; 3 with unmatched columns. Each file header was opened and checked.
- Microarrays (series matrix): limma now runs after joint quantile normalisation of all arrays in the contrast (`normalizeBetweenArrays`). Reason: series-matrix values are normalised per submission; e.g. GSE30655 naive controls were deposited separately (GSM950601-4 vs GSM760493-9) with a 0.46 log2 median shift that alone made 88% of probes nominally significant. Same model otherwise; synthetic self-check: 50/50 planted genes found, null FDR<5% = 0.001. All series-matrix array contrasts re-run; old outputs kept as *.prequantile-20261116. Groups deposited in separate batches are flagged in risk of bias (batch confounded with group cannot be removed statistically).
- New exclusions (verified_overrides.json): GSE106294_p1 (author DE table only), GSE270958_p1 (significance-filtered gene list only), GSE56267_p1 (gene-fusion reports, not expression), GSE301448_p1 (coordinates without gene IDs).
- New loader: per-sample StringTie/Cufflinks/ballgown GTF -> gene TPM (FPKM rescaled to 1e6), analysed with limma on log2(TPM+1) as a normalised table. Unblocks GSE112348_p1, GSE136405_p1. Self-check on real files: 28,140 and 52,459 genes, sums = 1e6.
- Kept, flagged for sensitivity analysis: GSE199067_p1 (single-cell all-cell pseudobulk; strong composition shift), GSE272485_p1 (11 v 8 vs naive control), GSE110141_p1 (2 v 2 Agilent, values centred/negative).

## 2026-11-16 (d) Full data audit before the analysis (all contrasts re-run from zero afterwards)
**Arm audit (all 236 contrasts; script audit.py + audit2.py, then GEO sample characteristics read by hand for every dataset containing KO/drug/coded groups):**
- Corrected arms (verified on GEO): GSE23651_p1 (drug-treated "Treatment" arrays removed; vehicle only), GSE242163_p1 (10 nM-treated removed; PBS ipsi vs PBS contra, paired by mouse), GSE245386_p1 (KO removed; WT MCAO vs WT sham), GSE283970_p1/p2 (control = mirror region of the same animal only, paired), GSE30655_p1 (control = FVB sham, deposited with the MCAO arrays, instead of separately deposited naive arrays; protocol comparator order sham > naive), GSE74052_p1 (control = matched WT no-stroke instead of an unrelated WT group), GSE35338_p1 (i.p.-saline astrocytes = LPS control, removed from the stroke arm), GSE32529_p1/p3 (stroke arm = 45-min MCAO untreated / saline / sham-preconditioned; 12-min "brief ischaemia" preconditioning and saline-only removed), GSE53737 (split: p1 = 5 d subacute, new p2 = 15 d chronic, same naive controls, different strata).
- New exclusions: GSE168934_p1 (all animals stroked, no non-stroke comparator), GSE23162_p1/p2 (Gpx1-/- only), GSE32529_p2/p4 (72 h arms contain no stroke), GSE331241_p1 (NanoString targeted panel), GSE339378_p1 (n=1 per condition; technical splits), GSE5902_p1 (two-colour arrays failed QC, see verified_overrides.json).
- Paired designs now carry explicit animal IDs (verified_overrides "individual"), not title parsing.
- Balanced young+aged arms (GSE142361, GSE145265, GSE225948_p3/p4, GSE261494, GSE166162, GSE55260): age entered as a fixed covariate (DESeq2 ~age+group; limma ~age+group); balance asserted per contrast. Age stays a registered moderator.
**Data repairs:** GSE345807 (GSM10016729 features.tsv.gz truncated at source: readable part is an exact prefix of the 5 identical feature files of the other samples and the matrix has the same 32,883 rows -> complete file substituted; original kept). GSE63 (no series matrix): derived matrix from the GEO sample records, probes P-called and >0 in all 6 samples (5,242). GSE16561 (series matrix NA in every probe): derived matrix from GSE16561_RAW.txt.gz, columns matched to GSMs by exact title (24,531 probes x 63).
**GSE303321:** columns = GEO library names (A1..F4). Operated side not stated anywhere; pre-declared rule (5 acute-injury genes) -> left hemisphere ipsilateral in all 4 mice (scores 6.2-8.3 vs sham <= 2.9; right 2.5-2.9). Contrast: WT left vs WT sham.
**Mixed-scale arrays (GSE9391, GSE196266, GSE28201, GSE33725):** raw files could not be downloaded at usable speed (NCBI ~10 KB/s on 16 Nov); Gate 2 now applies joint quantile normalisation (identical to the DE step) and records the original median spread, instead of blocking.
**Phases:** 57 contrasts got a phase from GEO/paper text (high confidence, verbatim quote each; PHASE_RECOVERY_2026-11-16.csv); medium-confidence assignments not applied; 48 remain unknown and are excluded from phase-stratified analyses only.
**QC metrics:** de_p1 now saves per-sample PCA/correlation/library size on the exact DE input (de/qc_metrics) and the DE input matrix itself (de/expr) for the public compendium.

## 2026-11-17 (night) Loader, identifier and orthologue audit before the meta-analysis
- **Loader bugs found and fixed (results of the affected contrasts are recomputed):** (1) 10x v2 files (plain matrix.mtx + genes.tsv; GSE142445) were not recognised and the first file was read as a table -> earlier GSE142445 DE was invalid; now read as 10x. (2) The per-sample fallback now refuses unknown file sets instead of reading the first file; deterministic rules added: per-sample cell matrix + cell metadata -> pseudobulk (GSE225948, read in chunks; SCT-corrected counts summed and rounded); raw counts preferred over normalised/RPKM files of the same sample (GSE137482, GSE246344 -> now DESeq2 on raw counts; GSE246344 had used RPKM); a single numeric column named '*count*' is the count column. Note: the earlier GSE225948 result was a valid pseudobulk reached because the counts file happened to be first.
- **Identifier cleaning before DE (all contrasts):** quotes, 'gene-'/'gene:' prefixes, Ensembl version suffixes and '_Symbol' tails stripped; transcript-level tables summed to genes via Ensembl 116 (counts/TPM only; log-scale transcript tables refused); ERCC spike-ins and HTSeq summary rows removed; duplicate ids summed (counts) or averaged (other). Self-test passed.
- **GSE74052:** control = matched WT non-stroke (WT-NS-1..4), mapping literal (zero padding only); the earlier mapper had flagged the arm choice.
- **Orthologues:** registered primary = Ensembl one-to-one (Compara release 116; pairs are stored once, so the human-first and mouse-first homology files are combined). HCOP (babelgene, >= 2 supporting sources, one-to-one in both directions) = registered sensitivity analysis. Ensembl-id inputs are mapped id -> orthologue directly (no symbol step), so unnamed macaque genes are kept. M. fascicularis uses its own Compara orthologues.
- **Array annotation:** Bioconductor platform packages or the GEO platform table, chosen by probe-id overlap (>= 50%), not by the declared GPL alone; probes hitting > 1 gene dropped; one probe per gene = highest mean expression (blind to the DE result).

## 2026-11-17 (night, 2) QC-figure review -> scale and design corrections
Triggered by the QC overview (23 contrasts with median within-group sample correlation < 0.9); each was opened.
- **Log-scale detection:** the array rule "log2 if 99th percentile > 100" missed ratio-to-median data (GSE23160: GeneSpring median-normalised, median 0.99, max 73). Replaced everywhere (QC Gate 2 and DE) by the full GEO2R auto-log rule. Only GSE23160_p1/p2 change; their Gate 2 was re-run on the log scale (requalify_arrays.py) and DE recomputed.
- **Two-colour common-reference arrays:** GEO defines VALUE as "normalized log10 ratio (Cy5/Cy3) representing test/reference" for GSE35589 (reference = Universal Reference RNA) and GSE38037 (reference = sham pool). Values converted to log2 (x log2(10)) before limma; without this the log2FC would be 3.32-fold too small. Group comparison of test/reference ratios is the standard common-reference analysis.
- **Excluded:** GSE28201_p1 (direct two-colour design, stroke and sham on the same dye-swapped arrays, so the group contrast does not apply; n = 4 arrays over two time points; implausible VALUEs, min -165). GSE9391_p1 (1,185-gene cDNA array normalised to two housekeeping genes, 29% zeros, within-group r = 0.31).
- **Vendor control probes** (ERCC, (+)E1A, AFFX-, -neg-, corner spots) are removed from all arrays before normalisation; all array contrasts recomputed. ERCC spike-ins removed from count data (GSE233811, GSE162955 recomputed).
- **QC metric:** within-group correlation and PCA now use expressed genes (upper half by mean), so sparse RNA-seq is not penalised by zeros; recomputed for all contrasts from the saved DE inputs.
- **Meta-analysis code:** the leave-one-dataset-out jackknife resamples only sides that keep >= 2 datasets (needed by the corrected statistic); otherwise the CI is reported as not estimable. REML guard for empty input. Cross-checked against metafor::rma(REML, knha) on random genes in every stratum (check_meta_vs_metafor.R).
- **Gene mapping bug fixed:** a stored R closure captured the loop variable, so 41 array contrasts were annotated with the wrong package and mapped 0 genes. Annotation is now computed when the best package is found. Platform tables are matched on all probe ids (not only annotated ones); Ensembl gene ids are preferred, and old Ensembl transcript ids are resolved to genes. Ensembl ids are resolved across species (a rhesus array on M. fascicularis samples maps via rhesus orthologues). All 208 contrasts are now mapped.

## 2026-11-17 (night, 3) Final corrections before the first meta-analysis
- **Array log transform** now follows GEO2R exactly (log2 of values > 0; values <= 0 -> missing) instead of log2(x+1). It matters for ratio-to-median data (GSE23160). All array contrasts were recomputed and the QC re-run.
- **QC Gate 3 (data quality), new uniform rule:** median pairwise sample correlation, on genes detected in all samples and on the analysis scale, must be >= 0.5. The rule does not apply to ratio-type arrays (GSE23160, GSE35589, GSE38037). Excluded: GSE53737_p1 (r = 0.31) and _p2 (r = 0.30), sparse RPKM tables; GSE270766_p4 (r = 0.30; 1,875 genes detected in all samples). The distribution separates cleanly: next lowest included contrast r = 0.60. Gate 3 is now an automatic pipeline step, and its failures are written to the QC log.
- **Meta-analysis BH bug (found by sanity check, fixed before any interpretation):** one missing p-value made every FDR value missing, so pooled FDR counts and the Jaccard overlap were wrong. Spearman concordance was unaffected. The function now adjusts over non-missing p-values (self-check matches R p.adjust).
- **Sanity check of pooled rodent brain profiles (expected biology):** HMOX1, LCN2, ATF3, CD14, TIMP1, SPP1, GFAP and CD68 are up 1-4 log2 units in every mouse and rat brain stratum (p down to 1e-16). The direction and size are as expected.
- **Human phases:** GEO and the accessible paper text give no sampling time for GSE16561, GSE22255, GSE202518 or GSE199819. These stay 'unknown' (registered rule: never guessed). As a result the phase-matched human blood stratum has 1 dataset (GSE58294, acute), and H3 cannot be tested as registered. Human blood is analysed pooled over phases. A sensitivity analysis treating clinically 'acute ischaemic stroke' cohorts as acute is labelled exploratory.
- **Execution:** concordance strata are computed in parallel (identical results to the serial run).

## 2026-11-17 (morning, model re-audit) Pairing detection and concordance implementation
- **Pairing bug:** paired (same-individual) designs were detected only when sample titles differed by a fixed word list; titles such as "16_infarct_core" / "16_contralateral" failed and 16 contrasts ran unpaired ("individuals not reported"), including the human post-mortem brain set GSE162955 (PCA: PC1 = 75% patient/batch, not group). Detection now also removes words present in every title of one arm and none of the other, and still requires a one-to-one match of the remaining keys. 13 of 16 contrasts are now blocked on the individual and recomputed; 3 remain unpaired because titles carry no shared id (GSE122345, GSE237227, GSE302342). For contralateral designs whose titles carry only a replicate index, that index is used as the block (same convention as before).
- **Concordance code:** a matrix implementation (fast_cc) replaces repeated table pivots; before every run it must reproduce the registered reference implementation (p1_meta.corrected_concordance + jackknife_ci) to 1e-9 on a real stratum, otherwise the run aborts.
- **When the noise correction is not estimable** (split-half reliability of a side <= 0, i.e. no reproducible signal across that side's datasets), the raw Spearman is reported, labelled, and the stratum is descriptive only (extension of the registered single-dataset rule).
- **Human data:** an independent search for missed or misclassified human datasets and for sampling times in the papers is documented in HUMAN-RESCUE-2026-11-17.*; an independent code review in CODE-REVIEW-2026-11-17.md.

## 2026-11-17 (independent code review, CODE-REVIEW-2026-11-17.md) -> fixes
- **Column matching (high):** columns are now matched against all samples of a dataset, exact matches before fuzzy ones. Audit of all 49 table-based contrasts: identical mapping to the previous matcher (no result affected).
- **Jackknife CI (high):** two-sample delete-one jackknife (variance summed over sides), t quantile with n_a + n_h - 2 df; CI reported only when both sides have >= 3 datasets, otherwise "not estimable". Both the reference (p1_meta.py) and the fast implementation changed together; the equality assert still applies.
- **Estimated counts (med-high):** audit of every non-array input found 4 datasets (6 contrasts: GSE223744, GSE283970 p1/p2, GSE246344, GSE280846 p1/p2) whose tables are RSEM/Salmon/featureCounts estimated counts (GEO data-processing text checked) but had been analysed as normalised tables without library-size normalisation. Rule added: non-integer, non-negative table with median column sum > 3e6 = estimated counts -> rounded -> DESeq2 (tximport convention). CPM (GSE155480) and FPKM (GSE202518) tables stay with limma, as before.
- **Duplicate ids / missing values in loaders:** summed and zero-filled only on a linear scale; on a log scale duplicates are averaged and rows with missing values dropped. Transcript -> gene always summed on the linear scale.
- **Low-count filter:** genes with mean normalised count < 10 in a DESeq2 contrast are not passed to the meta-analysis (unstable log2FC).
- **Probes annotated to several genes** are dropped (previously the first gene was kept for GEO platform tables).
- **Disclosure:** the registered PCA > 3 SD outlier rule cannot fire for n <= 10 samples (maximum possible |z| = (n-1)/sqrt(n)); stated in Methods. Gate 3 covers small datasets.
- **GSE196266:** PC1 (99%) separates three cohorts processed separately (male, female, old; each 8 stroke + 4 sham). Cohort entered as a fixed covariate (balanced across arms).

## 2026-11-17 Human data correction (HUMAN-RESCUE-2026-11-17.csv; evidence quotes there)
- **Screening labels corrected (not new searching):** an independent GEO re-search found no human ischaemic-stroke mRNA series missing from the registered search; but 5 series already in the screened list had been mislabelled as non-coding-only / other disease although they deposit genome-wide mRNA per sample with stroke and healthy-control arms. Added: GSE140275 (blood, 3 v 3, acute), GSE180470 (blood, 3 v 3, time unknown), GSE122709 (PBMC, 5 v 5 acute and 5 v 5 subacute, shared controls in different strata), GSE197829 (blood, 6 v 3, time unknown), GSE102541 (whole blood array, 6 v 3, acute). Transcript-level FPKM tables are summed to genes. All pass through the same QC gates.
- **Sampling times recovered from the authors' texts:** GSE16561 acute (draw within 24 h; source = authors' patent text describing the cohort), GSE22255 chronic (>= 6 months; source = first author's thesis), GSE186798 chronic (cohort entry >= 3 months post-stroke), GSE58294 acute.
- **GSE162955 (post-mortem brain) split by onset-to-death time** (paper Table 1): acute = patients 22, 35, 36 (40-62 h; 3 pairs); subacute = patients 16, 33 (88-100 h; 2 pairs); patient 32 (360 h) cannot form a contrast alone. Paired by patient.
- **GSE58294:** stroke arm restricted to the 23 samples drawn <= 3 h, before treatment. The 5 h and 24 h samples are the same 23 patients after tPA (treated arm, and repeated measures previously analysed as independent samples).
- Remaining unknown human sampling times: GSE202518, GSE199819, GSE331114, GSE180470, GSE197829.
- Housekeeping: files the helper cached on the shared Mac mini (not allowed by the PI's standing rule) were moved to the PI's PC and the cache removed.

- 2026-11-19 **H1 split into two layers, gene-set first and deconvolution second (deviation in ORDER, not in method).**
  The registered cell-type step (OSF §9 item 8) is deconvolution of bulk data (CIBERSORTx / MuSiC with
  species-matched single-cell references) plus cell annotation of single-cell data. Written and
  self-tested today: `pipeline/cellclass_concordance_p1.py`, which recomputes the registered
  cross-species concordance (noise-corrected Spearman, split-half reliability, leave-one-dataset-out
  jackknife CI — the same `p1_meta` estimator as `run_meta_p1.py`) restricted to the marker genes of
  five brain cell classes (myeloid, neuronal, astrocyte, oligodendrocyte, endothelial), and tests the
  registered H1 rule (myeloid > neuronal with non-overlapping 95% CIs, only where both classes have
  >= 2 datasets per side), plus a 10,000-permutation test of each class against the rest of the
  transcriptome (`p1_meta.geneset_test`). Reporting rule carried over unchanged: corrected value only
  where both split-half reliabilities >= 0.1 and |rho| <= 1, else raw Spearman and "descriptive only".
  Why this order: the gene-set layer needs no downloads and runs in minutes, so H1 gets an answer from
  data already on disk; deconvolution follows and is the one that can separate composition shift from
  within-cell change. BOTH are reported, and the gene-set layer is labelled as a gene-set analysis,
  never as deconvolution.
  **Open item before write-up:** the marker panel in the script is canonical/textbook, not taken from
  one published panel. Either cite a verified source panel or replace the table with the marker set of
  the single-cell reference used for deconvolution and re-run. The script reads an external TSV
  (`cell_class`, `gene`) for exactly this swap. No citation is to be invented.
  Self-test (run in the PC p1 environment, 19 Nov): synthetic data in which only myeloid markers are
  truly concordant gives myeloid raw rho 0.942 and neuronal -0.191, and a class whose markers are
  absent from the data is refused rather than estimated.
  Not yet run on the real data: it waits until the Paper 3 fMRIPrep run frees the PC, because
  concurrent heavy jobs on that machine cost two patients on 19 Nov.

- 2026-11-19 **`meta_out/CONCORDANCE.csv` on the PC is stale relative to the code.** It contains
  noise-corrected values outside [-1, 1] (mouse blood acute -2.048, CI up to +2.12 elsewhere) labelled
  "noise-corrected Spearman", which the current reliability guard in `run_meta_p1.py` (both sides
  >= 0.1 and |rho| <= 1) would have reported as raw Spearman, descriptive only. Both the master copy
  and the PC copy now contain the guard, so the table simply predates it. Action: re-run
  `run_meta_p1.py` after the Paper 3 run finishes; no figure or sentence may use the current file.

- 2026-11-24 **H4 agent list harvested from ClinicalTrials.gov before any H4 number existed**
  (registered item 7 requires the list be fixed *before* the analysis). 630 phase II/III
  interventional acute-ischaemic-stroke trials pulled via REST API v2; raw JSON kept verbatim;
  `h4/h4_agent_list.py` holds the written selection rules and its self-test, so the 264 candidate
  agents are reproducible from the saved responses with no hand curation. At harvest time the only
  concordance table on the PC was the stale 17 Nov one and the re-run had not been performed.
  **Open item:** the registered wording is "ClinicalTrials.gov + reviews", and ClinicalTrials.gov
  does not state which agents were given *as neuroprotectants*. The final list must be anchored on
  citable reviews and intersected with this harvest, with disagreements recorded; target genes
  mapped only from sources that state them. See `h4/README.md`. Until then the CSV is a harvest,
  not the registered list.

- 2026-11-24 **Registered meta-regression (item 6) is only partly runnable: stroke model type and
  occlusion duration were never extracted.** Item 6 regresses concordance on "species, model type,
  occlusion duration, phase, region, sex, age and platform". Checked every table on the PC:
  `meta/ANALYSIS_SET.csv` holds species, tissue, phase, n, comparator and platform; the 309 per-sample
  sheets (`meta/sample_sheets/*.tsv`) hold region, sex, age and cell type. **Neither holds model type
  or occlusion duration as a field.** A model word (MCAO / photothrombotic / embolic / endothelin)
  appears in free text in only **116 of the 309** sheets, and then inside `title` or the `timepoint`
  prose (e.g. "QDBS/MCAO group, biological rep1"), not in a column. The protocol's own rule is that
  fields not stated are left blank and never guessed, so these two covariates cannot be reconstructed
  from what is on disk.
  Consequence: the meta-regression on **species, phase, region, sex, age and platform can run now**
  and must be labelled as covering those terms only. **H2** (primate vs rodent) does not depend on the
  missing fields, but the macaque side has k=1 dataset in each stratum, so under the registered
  single-dataset rule it is descriptive only. **H3** (phase matching) does not depend on them either.
  Route to closing it: the stroke model and occlusion duration are usually stated in the GEO
  series-level metadata (`!Series_summary`, `!Series_overall_design`) already downloaded in
  `research-data\P1-GEO`, which is machine-readable and quotable as provenance. That is an
  extraction pass plus verification, not a script change, and it is a prerequisite for the full
  item 6. This was found before any meta-regression was run.

- 2026-11-25 **H1's registered primary test returned "not testable" in all 20 strata, because the
  human side of the cell-class gene panels has almost no split-half reliability.** The re-run
  (`run_meta_p1.py` then `cellclass_concordance_p1.py`, finished 2026-11-25T01:51:55, both rc=0,
  outputs `meta_out/CONCORDANCE.csv`, `CELLCLASS_CONCORDANCE.csv`, `H1_TEST.csv`) produced panel-level
  Spearman estimates in 25 of 100 class rows, but a usable 95% CI in only 3 of them
  (mouse blood acute myeloid, rat blood acute myeloid, rat blood all myeloid) — and those three CIs
  are far wider than ±1. The registered H1 rule needs **non-overlapping 95% CIs on both classes**, so
  `H1_TEST.csv` reports `not testable (a class has no usable CI)` for all 20 animal-human pairs.
  **Cause, not a bug:** the reporting guard requires both reliabilities ≥ 0.1. Human brain has k=3
  datasets, and across them the 30-gene myeloid panel's effect ranks barely replicate:
  `rel_human = 0.0017` for myeloid and `0.272` for neuronal in every brain comparison
  (human blood: 0.439 acute, 0.221 all). With `rel_animal` as high as 0.98 (mouse brain), the
  correction is undefined on the human side, so no CI is emitted. A 30-gene panel over 3 human
  datasets is simply too thin for a split-half estimate.
  Descriptively, the panel ρ do **not** show a consistent myeloid > neuronal pattern either: myeloid
  is higher in mouse brain (acute 0.416 vs 0.261, subacute 0.220 vs 0.031, all 0.348 vs 0.324) but
  **lower** in rat brain (all 0.196 vs 0.662, subacute -0.065 vs 0.945, acute 0.382 vs 0.431) and in
  macaque brain (0.154 vs 0.633). So H1 is not merely underpowered here, it is unsupported in the
  direction registered, in 4 of 7 brain strata.
  Three honest routes, none chosen yet (needs the lead author's decision): (a) report H1 as **not testable**
  with these reasons and the descriptive table; (b) pre-specify an **amendment** replacing the
  reliability-corrected CI with a gene-level bootstrap or permutation CI on the raw panel ρ, which
  does not need a split-half estimate, and declare it before looking at the result; (c) enlarge the
  **human brain corpus** (k=3 is the single binding constraint for every brain stratum) and re-run.
  Pre-deconvolution tissue-level concordance is unaffected and did produce primary estimates:
  corrected ρ 0.70-0.81 for mouse and rat brain vs human brain, but every one of those CIs includes 0
  and exceeds +1, so the point estimates cannot carry a claim on their own either.

- 2026-11-25 **Seven implementation bugs found and fixed in the registered estimator chain.** All were
  found by reading the code and the outputs, before any of them reached a manuscript number. The old
  outputs are kept as `meta_out/*.prebugfix-20261124`.
  1. `run_meta_p1.py` wrote the corrected statistic's jackknife CI onto rows whose reported `estimate`
     is the RAW Spearman, so the interval belonged to a different quantity (e.g. mouse blood all:
     estimate -0.122 with CI -7.17 to 4.85). A CI is now written only where the corrected value is
     reported, and a `ci_note` column marks bounds outside [-1,1] rather than clipping them.
  2. `cellclass_concordance_p1.py` gave the permutation test the already-marker-restricted frames AND
     their own gene list as the "gene set", so each cell class was permuted against itself: the null
     drew the identical set 10,000 times and `perm_p` was 1.0 by construction in all 100 rows. It now
     receives the whole-transcriptome pooled profiles and the marker set. A regression assert covers it.
  3. `reliability()` / `relia()` split an odd number of datasets as k//2 vs the rest (human brain k=3
     -> 1 vs 2) and then applied the equal-halves Spearman-Brown factor 2. Now equal halves, with the
     generalised formula and the real length ratio.
  4. The split-half correlations were averaged arithmetically, not on Fisher's z.
  5. The reliability was computed over genes present in >= 1 dataset while the concordance it corrects
     is computed over genes pooled from >= 2 datasets on both sides. It is now restricted to the same
     gene set, so the correction refers to the profile it is applied to.
  6. `test_stage2_loader.py` hardcoded `~/research/pipeline/qc_p1_stage2.py`, a path on the
     development Mac, so the test could never run on the analysis PC. Now resolved next to itself; it
     passes (`SELF-CHECK OK`), as do `test_limma.py` (50/50 true genes, null FDR 0.0005) and
     `p1_meta.py --selftest`.
  7. In the new `metareg_p1.py` the REML fixed point was written as an increment and tau^2 diverged to
     101 instead of 0.0225. Caught by a check that maximises the restricted likelihood directly; the
     two now agree to 1e-5 on 4/4 draws. Without that check the meta-regression would have produced
     confident, wrong intervals.
  Fixes 3-5 change every reliability, hence every corrected concordance, so the whole concordance
  layer is being re-run. The `FAST==REFERENCE` assertion (the fast implementation must reproduce the
  reference one on a real stratum) still holds after all five estimator changes.

- 2026-11-25 **New script `metareg_p1.py`: registered item 6, H2 and H3, at DATASET level.** Item 6's
  covariates region / sex / age / platform are dataset properties, and a stratum-level regression would
  fit 6 covariates to ~20 points. The unit is therefore one animal dataset: outcome = Fisher z of that
  dataset's Spearman against the pooled human profile of the same tissue, variance 1/(n_shared-3),
  random-effects REML with Knapp-Hartung t inference. **This also makes H2 testable**: at stratum level
  the macaques are k=1 and the registered single-dataset rule forces "descriptive only", while at
  dataset level there are several primate datasets. H3 is tested in blood only, because human brain is
  pooled over all phases (timing mostly unknown), and that is stated in the output.

- 2026-11-25 **10% metadata audit (registered second-reader sample) run against GEO's own SOFT records.
  16 of 24 rows are clean; 8 have findings. This does NOT satisfy the registered requirement that a
  second person check the sample** - the same party that built the sheet cannot be its reviewer. It is
  a pre-check to remove errors before the second reviewer's independent review.
  **Verified against the primary record and actionable:**
  - **GSE194326_p2 should be dropped.** The recorded comparator (naive control) does not exist in the
    deposit: the only non-stroke group is restraint-stressed mice (`treatment: RS (restraint stress)`).
    No group has n=3 (all n=2), and two of the eight samples are `tissue: amygdala`, not cortex.
  - **GSE212732_p1's stroke arm is contaminated.** n_stroke=16 is every non-sham sample. Untreated MCAO
    is 3 h = 3, 6 h = 4, 12 h = 4, i.e. **11**. The other 5 (GSM6544203-07) are self-contradictory in
    GEO: title `MCAO + Vehicle treated, biological rep 1-5` but source `MCAO_12 hours + NRG treated`.
    They cannot be classified from the record and must be excluded or resolved from the paper.
  - **GSE103661_p1's arm is unresolvable from GEO.** The NRG-treated arm and the vehicle arm both have
    exactly 3 samples (GSM2778490-92 vs GSM2778497-99), so the record cannot show which was used.
  - **Two GEO annotation hazards where our record is right but any automated re-extraction would break:**
    GSE38037 carries `treatment: sham` on all eight samples including the four tMCAO ones (only the
    titles distinguish them); GSE197829 carries `!Sample_source_name_ch1 = brain` on blood samples.
  - **Three rows need a protocol decision, not a data fix** (transgenic-exclusion rule): GSE175504_p1
    (stroke arm is `Cx3cr1-CreER+/-`, tamoxifen-dosed, only Nhe1 wild type) and GSE275939_p1/_p2 (all
    animals `Nestin-CreERT2:R26-yfp`, including controls). Lineage-reporter lines, not disease knockouts.
  - **GSE332910_p1**: tissue is striatum, not "mixed brain cells"; and n_stroke=6 is reachable only by
    pooling 0 h + 24 h RNA libraries or by counting RNA and ATAC libraries of the same three mice.
  - **GSE240368_p1**: n=3 is a mouse count, not a sample count. Only 2 biological GSMs exist
    (hashtag-multiplexed cDNA libraries), so 3 vs 3 cannot be taken from the sample list.
  **Checked and REFUTED (recorded so it is not repeated):** the audit reported that GSE212732 and
  GSE103661 "double-count the same arrays" because they share a series title, an overall-design
  sentence and four identically-named shams. They do not: the GSM accessions are disjoint
  (GSM2778490-99 vs GSM6544188-207) and a direct comparison of all 36,685 shared probes gives a best
  cross-deposit correlation of **0.995, never 1.000**, so these are distinct measurements. They are
  the same protocol from the same lab (sham-to-sham r = 0.992-0.993), which is mild non-independence,
  not duplication: handled by a planned leave-one-deposit-out sensitivity check, not by deleting a row.

- 2026-11-30 **PI decisions of 29 Nov, and the 25 Nov audit re-checked against the arms actually analysed.**
  The 25 Nov audit compared GEO's records with our `meta/sample_sheets/*.tsv`. It did not look at the arms
  the pipeline really uses (`mapping/verified_overrides.json` arms, else `meta/contrasts_by_phase_gsms.csv`).
  Re-checked on the PC on 29 Nov (read-only), contrast by contrast:
  - **GSE103661_p1: analysis was already right.** The arm used is GSM2778497-99 (vehicle) vs sham
    GSM2778493-96. Only the sample sheet lacks `treatment = NRG-1` on GSM2778490-92. No DE re-run needed.
  - **GSE332910_p1/_p2: analysis was already right.** The arm overrides hold only the `RNA` libraries
    (acute = 0 h x3 + 24 h x3 vs sham x3; subacute = 7 d x3 + 14 d x3 vs the same shams). No ATAC library
    was counted. Sheet fixes only: `region = striatum`, sham phase code.
  - **GSE212732_p1: real error, still to fix.** The arm used includes GSM6544203-07, which GEO labels both
    "Vehicle treated" (title) and "NRG treated" (source). Correct arm: GSM6544192-202 (QC already removes
    GSM6544198), so 10 vs 4. Needs an arm override, a DE re-run for this contrast, then the whole chain.
  - **GSE194326_p2: was already excluded** since 16 Nov (`review_exclusion` DROP: all animals
    restraint-stressed). It is not in `USED_CONTRASTS.csv`. PI confirmed the exclusion (29 Nov). The audit's
    extra facts (no naive group, n = 2 per group, two amygdala samples) are added reasons.
  - **GSE240368_p1: the audit note was wrong.** It called the contrast "1 vs 1 libraries". The contrast in
    use is 3 vs 3, paired by mouse: mapping D (16 Nov) took the per-cell hashtag labels from the authors'
    own Seurat object (`GSE240368_Myeloid_app.rds.gz`, 5,105 myeloid cells, 6 hashtag groups) and summed
    counts per mouse and hemisphere (library sizes 3.5-6.9 million, PC1 separates the arms). The PI was
    asked on 29 Nov with the wrong premise and answered "remove"; the corrected question was put to him and
    is **not answered yet**. Until he answers, the contrast stays as it was (included).
  - **Reporter / Cre-driver lines (GSE175504_p1, GSE275939_p1/_p2): no deviation at all.** The registered
    protocol (section 9.0) already says "reporter or Cre-only lines and flox-without-Cre controls count as
    wild type". PI confirmed: keep. Limitation to state: Cx3cr1-CreER is a knock-in, so those mice carry one
    Cx3cr1 allele.
  - **H1 route chosen by the PI: report the registered test as "not testable" AND add a clearly labelled
    secondary test.** Draft: `OSF-AMENDMENT-1-H1-DRAFT.md` (gene-level bootstrap and label-permutation test of
    myeloid minus neuronal raw Spearman; marker panel replaced by McKenzie et al. 2018, Sci Rep 8:8868,
    PMID 29892006, via BRETIGEA 1.0.3 `markers_df_brain`, top 50 per class). The amendment discloses that
    the descriptive panel correlations from the provisional marker list were already seen. **Nothing of
    the new test may be run on real data before the PI posts the amendment on OSF.** BRETIGEA was archived
    from CRAN on 2026-11-21; version 1.0.3 is in the CRAN archive.
  - **Still open, PI's call:** GSE199819 (human blood; patients' mean age about 39 vs controls about 75, no
    paper, patients labelled "severe atherosclerosis"): out of the main analysis or kept with a limitation.
  Nothing was changed on the PC on 29-30 Nov. The PC went offline before the fixes could be applied.

- 2026-12-01 **GSE212732_p1 arm corrected, GSE199819_p1 moved to sensitivity only, three sheets relabelled; full
  downstream re-run started.** All on the PC, each step with a backup (`*.pre-armfix-20261201`,
  `*.pre-labelfix-20261201`, `*.pre-excl199819-20261201`); scripts in `pipeline/special/` and `F:\research-data\kit\`.
  - **GSE212732_p1 (rat brain, acute):** arm override written to `mapping/verified_overrides.json`: stroke =
    GSM6544192-202 (untreated MCAO 3 h x3, 6 h x4, 12 h x4), control = GSM6544188-191. GSM6544203-07 are left
    out because GEO contradicts itself (title "MCAO + Vehicle treated", source "MCAO_12 hours + NRG treated").
    The registered array QC (`qc_p1.gate2_array`, unchanged rule) was re-applied to the new arm: scale pass,
    intensity pass, **PCA outlier: none**. On 30 Nov this log predicted "10 vs 4" because GSM6544198 had been
    flagged; it was an outlier only relative to the old 16-sample arm, so under the same rule it now stays:
    **11 vs 4**. DE re-run for this contrast only (limma, 36,685 probes): 2,143 probes at FDR < 0.05
    (was 3,670 with the contaminated 15 vs 4).
  - **GSE199819_p1 (human blood, 4 vs 3): PI decision of 1 Dec 2026, taken before any corrected result existed:
    out of the main analysis, sensitivity analysis only.** Reasons, all independent of the results: patients
    about 39 y vs controls about 75 y (GEO: 20-73 y vs 70-85 y), no publication, patients labelled "severe
    atherosclerosis", sampling time unknown. Added to `exclude` and to `qc/QC_LOG.csv` as `review_exclusion`
    DROP (same mechanism as every other review exclusion); its DE output is kept as `.excluded` for the
    sensitivity run. Analysed comparisons: 210 -> **209**; human comparisons 17 -> **16**. This is a deviation
    from the registered analysis set and is reported as such.
  - **GSE240368_p1: PI decision of 1 Dec 2026: keep** (asked again with the correct description: 3 vs 3,
    paired by mouse). No change to the analysis.
  - **Sheet labels (no arm changes):** GSE212732 GSM6544203-07 `treatment` = unclear (title vehicle / source
    NRG); GSE103661 GSM2778490-92 `treatment` = NRG-1 and GSM2778497-99 = vehicle; GSE332910 `region` =
    striatum for all samples (series summary: "landscape of the striatum"). The GSE332910 region now enters
    the dataset-level meta-regression as striatum instead of unknown. The "sham phase code" item from 30 Nov
    was not applied: the intended value is not written anywhere, so the sham rows keep an empty phase.
  - **Re-run** (`kit\p1_chain_20261201.cmd`, log `F:\research-data\logs\p1_rerun_20261201.log`, started
    07:48 PC time): qc_recompute -> gate3 (0 FAIL of 210) -> sync_excluded -> genemap (Ensembl, HCOP) ->
    run_meta -> cellclass (registered test and descriptive table only; the Amendment-1 secondary test is NOT
    run, the amendment is not posted) -> metareg -> metafor check -> compendium -> Fig 1 data and figure.
    Previous outputs kept as `meta_out\*.pre-armfix-20261201`.

- 2026-12-01 **Stroke model type and occlusion duration extracted from the GEO series text; registered item 6
  now runs with model type.** Closes the gap logged on 24 Nov. `pipeline/special/p1_model_text_20261201.py`
  pulled the series title / summary / overall design and the sample protocol lines of all 153 analysed datasets
  from the series matrices already on disk (`meta/MODEL_TEXT.jsonl`). For the 141 animal datasets a keyword
  first pass was followed by reading every non-trivial case (`special/build_model_type.py`, overrides with the
  quote). Result `meta/MODEL_TYPE.csv` (copy: `projects/01/MODEL_TYPE-2026-12-01.csv`), one quote per entry:
  transient MCAO / ischaemia-reperfusion 68, MCAO with type not stated 26, permanent MCAO 19, photothrombotic 9,
  distal MCAO with permanence not stated 6, thromboembolic 2, **not stated 11**. Occlusion duration is stated
  for **28 of 141** (30 to 120 min; 60 min in 14). Nothing was inferred from the paper or from lab habit:
  "MCAO" without transient/permanent stays "type not stated", "dMCAO" without the word permanent stays
  "permanence not stated", and a time after stroke ("3 h MCAO" as a sampling time) is not a duration.
  **This is an AI extraction and has had no human second check yet**; it joins the 10% second-reader sample.
  - `metareg_p1.py` changed (self-test passes, incl. a new check that a duration is fitted as a slope): stroke
    model is a seventh term in the main dataset-level model. **Deviation:** occlusion duration is NOT in that
    model, because 113 of 141 datasets do not state it and including it would drop most of the data or force
    imputation; it is fitted alone in the brain datasets that state it (model "brain, occlusion stated") and
    reported with its n. The six-term outputs of today's re-run are kept as `meta_out\*.6terms-20261201`.
  - Decided before any model-adjusted number existed: categories are used as extracted, no merging of levels
    after seeing coefficients.

- 2026-12-01 (later) **Stroke-model table re-read by two independent AI readers; Amendment 1 written into an OSF
  draft update.** Two fresh agents each extracted half of the 141 animal datasets from the GEO text with the written
  rule sheet and without seeing the first table. Agreement on model class 135/141 (Cohen's kappa 0.94). Every
  disagreement was resolved against the record text: the second reading was adopted in 16 datasets (5 classes and 13
  occlusion times the keyword first pass had missed, e.g. "transient (60 min) middle cerebral artery occlusion"),
  the first reading kept in 2 (GSE35338, GSE21136, reasons in the table). Final `MODEL_TYPE.csv`: transient 72,
  MCAO type not stated 22, permanent 19, not stated 10, photothrombotic 9, distal with permanence not stated 6,
  thrombotic/thromboembolic 3; occlusion duration stated for 41. Both readings and the resolution are columns of the
  table. This is still not a human check.
  - **GSE202518 timing:** the paper (Kanki 2023) was obtained by the PI and read: blood "on admission", no time from
    onset. Phase stays unknown (quotes in `phase_evidence/TIMING_EVIDENCE.md`).
  - **Amendment 1** (H1 secondary test with the McKenzie/BRETIGEA panel; the deviations above; exploratory analyses
    declared in advance: matched-size benchmark, rodent phase matching, evidence map, core gene set, added sensitivity
    runs) was written into OSF draft update `6b0e13135e6bf7aaed14ee7b` (fields: explanation of existing data, measured
    variables, statistical models, inference criteria, data exclusion, exploratory analysis). Exact text:
    `OSF-AMENDMENT-1-POSTED-TEXT.json`. One sentence of the 30 Nov draft was corrected against the 25 Nov table before
    filling: myeloid was above neuronal in all four mouse brain comparisons and in one of three rat comparisons, not
    "below in all three rat comparisons". **Not submitted yet (the PI submits). None of the declared analyses may run
    before the update is approved.**

- 2026-12-01 **Amendment 1 posted and approved on OSF (osf.io/kmj4n): schema response `6b0e13135e6bf7aaed14ee7b`,
  `date_submitted 2026-12-01T00:28:17 UTC`, `reviews_state = approved`** (submitted by the PI; state read back
  through the OSF API). From this time the secondary H1 test and the exploratory analyses 1-5 of the amendment may
  run. No number of any of them existed before this time.

- 2026-12-01 **Independent code audit (fresh AI reviewer, unanchored) and its consequences.** Verified correct by
  independent re-implementation: per-gene random-effects pooling (mean, Hartung-Knapp SE, CI, p, I2, prediction
  interval, BH: agreement to 1e-15 over 343 genes), REML tau2, the fast-versus-reference concordance, one contrast per
  dataset per stratum, the jackknife and Spearman-Brown formulas, sign conventions. Defects found, all fixed the same day
  before any affected number was used:
  1. `metareg_p1.py`: the unit was the contrast, not the dataset (193 contrasts of 141 accessions entered as
     independent, and the human reference pooled contrasts rather than datasets). Now one contrast per accession
     (largest n, ties by id) on both sides, as the registration and Amendment 1 say. **The 25 Nov H2 result was computed
     on the wrong unit and is superseded.**
  2. `metareg_p1.py`: age and region were free-text sheet strings (29 one-off age levels) and exactly aliased terms
     shared an effect silently. Ages are now mapped to four classes with cut-offs fixed before any age result was read
     (young < 13 weeks, adult to < 10 months, middle-aged to < 18 months, aged >= 18 months; primates unclassified);
     aliased columns are dropped and named in the output.
  3. `metareg_p1.py` H3: the code could return "supported" when all animal datasets sit in one phase (it then only
     compares two human references). It now returns "not testable" unless animal datasets exist in two phases with a
     human reference. The reported H3 outcome ("not testable") is unchanged.
  4. A dataset's raw correlation falls with its own noise: a sensitivity model with log sample size is now fitted and
     reported next to the main model.
  5. `cellclass_concordance_p1.py`: n_genes counted genes seen in one dataset per side, not genes pooled on both; fixed,
     and the script no longer crashes when given a marker file.
  6. `qc_p1_stage2.py load_manual`: summed duplicate ids and zero-filled on any scale. Checked on the PC against all 59
     analysed manual mappings: none is a log-scale table with duplicate ids or missing cells, so **no DE result
     changes**; the loader now uses the same rule as `load()`.
  Not fixed, stated as limits: the outcome of the dataset-level regression is a raw correlation (no noise correction
  at dataset level); I2 near 1 is by construction.

- 2026-12-01 **First results of Amendment 1 (run 08:38-08:40 PC time, after the OSF approval at 08:28 PC time).**
  `amend1_p1.py` (self-test passes), outputs `meta_out/H1_SECONDARY*.csv`, `CORE_*.csv`.
  - **Secondary H1 test (published panel, top 50): inconclusive in both confirmatory comparisons, and the point
    estimates run against H1.** Mouse brain vs human brain: myeloid rho -0.10, neuronal rho 0.30, delta -0.39
    (bootstrap 95% -0.79 to 0.02; one-sided permutation p for delta > 0 = 0.98). Rat: -0.10 vs 0.22, delta -0.33
    (-0.72 to 0.09; p 0.98). Leave-one-human-dataset-out deltas range -0.48 to 0.12 (mouse) and -0.36 to 0.07 (rat).
    Top-25 and top-100 panels agree in sign. H1 as registered (myeloid more concordant than neuronal) is not supported.
  - **Cross-species core gene set, brain:** 3,386 genes are significant with the same sign in mouse and rat; of the 3,339
    measured in human brain, **2,534 (75.9%, 95% CI 74.4-77.3%) have the same sign in human** (chance 50%; permutation
    null mean 1,661; p = 0.0001). 1,735 also agree in macaque, 582 are discordant in macaque, 217 are not measured
    there; 255 reach nominal p < 0.05 in human. Blood: no gene is significant with the same sign in both rodents, so
    there is no blood core set. Caveat written now: in bulk tissue a shared direction can come from shared changes in
    cell composition (neuron loss, immune infiltration); only deconvolution can separate that.

- 2026-12-01 **Main re-run finished (10:13 PC time, all steps rc 0; 209 comparisons, 2,193 samples in the compendium).**
  - Tissue-level concordance is unchanged by the two corrections: raw Spearman mouse brain vs human brain 0.35 (all
    phases), rat 0.33 (was 0.331), noise-corrected 0.64-0.74 with every interval including 0; blood between -0.21 and
    0.07, descriptive only.
  - Meta-regression on the corrected unit (one dataset per accession; brain n = 131, 3 primate datasets): **H2 not
    supported**, primate-vs-rodent coefficient -0.09 (95% CI -0.22 to 0.05). Stroke model type, sex, age class, phase and
    species have no coefficient whose interval excludes 0; occlusion duration alone (38 datasets) has slope 0.004
    (-0.03 to 0.04). Three region/platform terms exclude 0 nominally among 39 terms (no multiplicity correction; not
    interpreted). H3 remains not testable.
  - Sensitivity, human blood without GSE16561: same picture (raw -0.22 to 0.07), so the post-thrombolysis samples
    do not drive the absence of agreement in blood.
  - The new `run_meta_p1_new.py` (output-folder and subset options) reproduces the primary blood rows exactly
    (7 of 7 rows identical), so the sensitivity runs use the same estimator.

- 2026-12-01 **Registered H1 test repeated once with the published panel (Amendment 1, B), 10:14-10:18 PC time:
  "not testable" in all 20 comparisons again** (a class has no usable interval; same cause, the human side).
  Descriptively, with the McKenzie/BRETIGEA top-50 panel the neuronal estimate is above the myeloid one in every
  rodent brain stratum (e.g. mouse all phases: myeloid -0.10, neuronal 0.59; rat: -0.10 and 0.48), the opposite of
  what the provisional list showed in mouse. The provisional-panel outputs are kept as
  `meta_out\*.provisional-panel-20261201`. Final results of the day were copied to the MacBook
  (`PC-Backup-2026-12-01/p1_final.tgz`, checksum verified).

- 2026-12-01 **Amendment 1 exploratory 1-2 results (run 10:18 PC time).** Matched-size benchmark: 3 mouse brain datasets
  agree with the rest of mouse at median raw rho 0.58 (95% of draws 0.19-0.78); human vs mouse (0.35) sits at the 11.5th
  percentile, i.e. about 60% of that ceiling (rat: 0.33 vs 0.58, 9th percentile). Between rodents with 3 datasets: median
  0.48-0.52. Rodent phase matching: matched phase agrees better than mismatched in both directions (mouse tested: mean
  diff z 0.10, 95% CI 0.07-0.14; rat tested: 0.10, 0.04-0.15). Sensitivity array-only and sequencing-only finished rc 0
  (sequencing-only has 1 human brain dataset -> descriptive only). Remaining queue: without largest dataset, HCOP, then H4.

- 2026-12-01 **Evidence map: sex and age read by two independent AI readers for all 153 datasets; agreement 153/153 on sex
  and on age class.** `DATASET_COVARIATES-2026-12-01.csv`, `EVIDENCE_MAP_sex_age-2026-12-01.csv`. Animal datasets (141): male
  only 66, female only 2, both sexes 9, not stated 64. Rodent datasets (138): 8 include aged animals (1 aged only), 59 state
  no age. Age classes use the cut-offs fixed earlier today. Two AI readers of the same family are not a human check.
- 2026-12-01 **Amendment 2 posted and approved on OSF (schema response `6b0e61baacefcfbb5de66986`, submitted
  2026-12-01T05:58:08 UTC): the cell-type layer uses marker-based relative proportions (BRETIGEA brainCells) instead of the
  registered reference-based deconvolution**, for the reasons and with the limits stated in `OSF-AMENDMENT-2-POSTED-TEXT.json`.
  Scripts `deconv_p1.R`, `deconv_meta_p1.py` (self-test passes) were written before and run only after the approval
  (queued 14:0x PC time; log `logs\p1_deconv_20261201.log`). The gene-mapping export it needs (`genemap_featmap\featmap`)
  is a copy of the registered mapping step with one extra output file per comparison.

- 2026-12-01 **H4 run (14:0x PC time), PROVISIONAL: the agent list is the review-anchored draft of today (85 agents from 8
  reviews, 47 with a sourced target; file SHA-256 E993A219...A7559D), fixed before any H4 number existed but not yet
  checked by a human.** `h4_p1.py`, registered test (`p1_meta.geneset_test`, 10,000 random sets of equal size, one-sided
  "lower"). Targets of failed or neutral agents (99 genes measured on both sides): Spearman within the set 0.53 in mouse
  brain vs human brain against a random-set mean of 0.35 (p for lower = 0.975); rat 0.54 against 0.33 (p = 0.988). All
  tested agents (118 genes): 0.59 and 0.58. **H4 is not supported; the targets are more concordant than random genes,
  not less.** Registered item 7 also names pathways; only target genes were tested.

- 2026-12-01 **Cell-type layer run (Amendment 2; 14:05-14:11 PC time, after the approval at 13:58 PC time).** 184 brain
  comparisons, all with estimates. Pooled standardised shift of the marker-based proportion estimate, stroke vs control,
  all phases, one comparison per dataset, sorted-cell datasets excluded: **mouse (k = 57): myeloid +3.38 (95% CI 2.24 to
  4.52), endothelial +1.42 (0.53 to 2.31), neuronal -0.89 (-1.49 to -0.28), astrocyte +0.19 (-1.26 to 1.63); rat (k = 32):
  myeloid +2.65 (1.42 to 3.88), neuronal -1.24 (-1.85 to -0.63), endothelial +0.90 (-0.21 to 2.02), astrocyte -0.90
  (-2.07 to 0.28). Human brain has only k = 2 usable datasets and every interval is uninformative** (myeloid -0.46, -5.94
  to 5.02; neuronal -0.32, -1.33 to 0.68). Core genes vs markers (top 1,000 per cell type): core genes that go UP are
  enriched for myeloid markers (274 vs 69 expected, odds ratio 6.7), endothelial (142 vs 68, 2.5) and OPC (103 vs 69,
  1.6); core genes that go DOWN are enriched for neuronal markers (290 vs 77, odds ratio 6.3). So a clear part of the
  shared response is immune-cell gain and neuron loss in the sampled tissue, as cautioned when the core set was first
  reported. Outputs `meta_out/DECONV_*.csv`, `CORE_MARKER_ENRICHMENT.csv`.

## 2026-12-01 (16:15 PC time) Sensitivity runs read (brain all vs human brain all, raw Spearman; corrected in brackets)
- Main: mouse 0.352 (0.74, k 94/3), rat 0.330 (0.73, k 35/3).
- Without largest dataset per stratum: mouse 0.352 (0.74, k 93), rat 0.332 (0.73, k 34).
- Rat without GSE103661: 0.332 (0.73). Rat without GSE212732: 0.332 (0.73) (identical to the without-largest rat row, so GSE212732 is the largest rat dataset).
- Arrays only: mouse 0.258 (0.65, k 18, human k 2), rat 0.283 (0.64, k 20); no jackknife CI.
- Sequencing only: mouse 0.268 (k 76), rat 0.228 (k 15); human k 1, so raw and descriptive only.
- Blood without GSE16561: reported earlier (about 0). HCOP orthologue run still running at this time.
- Reading: no single dataset or platform drives the tissue-level result. Not yet done: run with GSE199819 included.

## 2026-12-01 (16:20 PC time) Meta-regression re-fitted with the two-reader sex and age table
- Change: `metareg_p1.py` now takes sex and age class per dataset from `meta/DATASET_COVARIATES.csv` (the two-AI-reader table of 1 Dec, 153/153 agreement, no human check yet) instead of the free text of the sample sheets. Same registered covariates, same age cut-offs (fixed 1 Dec before any age result); only the source of the values changed. Mapping: male only / female only / both sexes -> male / female / mixed; "multiple groups" -> mixed; not stated, primate or not classifiable -> unknown. Self-test passes on the PC.
- Previous outputs kept as `METAREG_sheetcov_20261201.csv` and `DATASET_CONCORDANCE_sheetcov_20261201.csv`.
- Brain model, 131 datasets (reference level = unknown): sex female +0.10 (CI -0.07 to 0.27, 2 datasets), male -0.02 (-0.08 to 0.03, 58), mixed 0.00 (-0.09 to 0.10, 8); age adult -0.04 (-0.10 to 0.03, 26), young -0.01 (-0.07 to 0.05, 33), mixed -0.03 (-0.12 to 0.06, 10), aged -0.07 (-0.34 to 0.20, 1 dataset). No term excludes 0, as before.
- H2 unchanged (not supported), H3 unchanged (not testable).
- Reading: with 2 female-only and 1 aged-only brain dataset, the existing data cannot answer whether sex or age changes agreement with human. That is a statement about the field, not evidence of no effect.

## 2026-12-01 (16:25-16:35 PC time) Last sensitivity run, a correction to an earlier summary, draft figures
- HCOP orthologue table instead of Ensembl: mouse 0.344 (corrected 0.73, k 94/3, 14,333 genes), rat 0.329 (0.72, k 35/3). Same picture. All sensitivity runs are now finished (`POST3_END` 16:25 PC time).
- Correction: earlier notes said "no covariate excludes 0" in the meta-regression. That is true for species, phase, stroke model, sex, age class and occlusion time. Two other terms have nominal intervals that exclude 0 in the brain model: "platform: bulk RNA-seq (not in GEO inventory)" +0.28 (CI 0.03 to 0.52, p 0.026) - this level is ONE dataset - and "region: cortex vs unknown" -0.07 (CI -0.15 to -0.001, p 0.046). 36 terms were fitted without multiplicity correction, so about 2 nominal results are expected by chance. Reported as such, not as findings; not highlighted in Fig 4a.
- Draft figures 2-5 from `pipeline/figs_p1.py` (one script for all four instead of one script per figure as the figure plan said; one command rebuilds them: `python figs_p1.py <root>`). Built-in check: the correlation recomputed from the pooled files equals CONCORDANCE.csv (0.352 on 15,781 genes; 0.330 on 15,257). Not done: Fig 3 pathways and per-gene forest plots, Fig 5 b and c, Fig 1 redo, journal width/font check, captions. Fig 5a is provisional (drug list not human-checked).

## 2026-12-01 (16:33 PC time) Sensitivity run "human blood with GSE199819 included" started
- This is the sensitivity analysis that the PI decision of 1 Dec kept GSE199819_p1 for. Setup: its kept DE file (`de/GSE199819_p1.tsv.gz.excluded`) and its old index row (from `DE_INDEX.csv.pre-armfix-20261201`) were put in a separate folder `de_s199819`; `genemap_p1.R` mapped it alone (26,127 human genes) into `genemap_s199819`; `special/p1_s199819_concat_20261201.py` adds those rows to a copy of the current LONG file; `run_meta_p1.py` then runs with `P1_TISSUE=blood`, output `sens_blood_with_GSE199819`. The main analysis files are not touched. Job file `special/p1_s199819_20261201.cmd`, log `F:\research-data\logs\p1_s199819_20261201.log`. Result: to be added below when the run ends.

## 2026-12-01 (evening, PC time) GSE199819 sensitivity result, figure redesign, supplementary figures, drug-list verification started
- Sensitivity "human blood with GSE199819 included": mouse blood all phases -0.12 (main -0.13; 8 vs 10 datasets), rat -0.08 (main -0.09; 5 vs 10). No change. The noise-corrected value of this run is unstable (reliability near the 0.1 cut-off) and is not shown in Fig S2.
- New derived tables for figures only (`pipeline/figdata_p1.py`): SENS_SUMMARY.csv, GENE_FOREST.csv (example genes by rule: four-species, human-supported core genes with the largest absolute mouse change, two per direction: CCL2, CD44, GPM6A, LGI1), CORE_PATHWAYS.csv.
- CORE_PATHWAYS is EXPLORATORY and not in the registration: Fisher exact test of core up / down genes against the 49 MSigDB Hallmark 2020 sets (Enrichr library download of 1 Dec 2026, SHA-256 4275592957a1587652092bb398cf77216fde5b8daa2aedaa0e016f7d10bbdb81), universe = 15,007 genes pooled in mouse, rat and human brain, BH over 100 tests. Up genes: TNF-alpha/NF-kB (79 of 182), interferon gamma (73 of 160), E2F targets, inflammatory response, IL-6/JAK/STAT3 and others (34 tests with FDR below 0.05 in all); down genes: only 2 small sets (Hallmark has no neuronal sets). Fig 3c shows the top 10 sets for up genes; the full table goes to the supplement.
- Figures redrawn (`pipeline/figs_p1.py`, new palette: human = dark ink, red = up, blue = down): Fig 2 (6 panels, adds sensitivity summary), Fig 3 (6 panels, adds pathways, four-species heat map, example genes), Fig 4 (6 panels: registered covariates only in panel a, full regression moved to Fig S3; adds cell-type signal over time). Supplementary figures S2-S6 by `pipeline/figs_supp_p1.py` (sensitivity, full meta-regression, cell-type signal per comparison, marker-gene agreement, who was studied). S1 = existing quality-control figure. Fig 1 redo and Fig 5 wait (Fig 5 for the verified drug list). A descriptive number newly printed in Fig 2a/b: share of all genes with the same sign in animal and human (62% mouse, 60% rat).
- Drug list (H4): two independent AI readers started (reader A checks every row of the draft against primary trial sources and ChEMBL / GtoPdb; reader B works from the agent names only). Their tables: h4/H4_VERIFY_A.csv, h4/H4_VERIFY_B.csv. A third agent collects the closest published papers (PRIOR-WORK-AND-FIGURE-PATTERNS-2026-12-01.md). The H4 list decisions left open on 1 Dec (which outcome labels count as failed; which rows stay) are now made AFTER a provisional H4 result was seen, so H4 will be reported for every reasonable list definition, not for one chosen definition.

## 2026-12-01 (night, PC time) H4 drug list verified by two independent readers; H4 reported for nine list definitions
- Verification: reader A checked every row of the review-anchored draft (107 agents) against primary trial reports (PubMed, ClinicalTrials.gov) and ChEMBL 37 / Guide to Pharmacology 2026.3.1; reader B did the same from the agent names alone, without seeing the draft or reader A. Both are AI readers (no human check yet). Every quote and ID in both tables was machine-checked against the saved API responses (`h4/verify_A_evidence`, `h4/verify_B_evidence`).
- Agreement (`h4/H4_RECONCILE_REPORT.md`, script `pipeline/h4_reconcile_p1.py`): outcome label identical for 102 of 107 agents (95.3%, Cohen's kappa 0.94); among the 95 rows where both found a primary source 97.9% (kappa 0.97); failed vs not failed kappa 0.98. Database targets: identical gene sets for all 39 agents where both readers found a record. 2 disputed labels (natalizumab: harm vs no benefit; semaglutide: no benefit vs no efficacy result) were NOT resolved by choice; they enter only the per-reader definitions. Caveat: both readers used the same public sources, so agreement is not independence of evidence.
- Final labels (`h4/H4_FINAL.csv`): no benefit 42, harm 5, mixed 4, positive 14, no efficacy result yet 31, no primary source found 9, disputed 2. Against the review-anchored draft, reader A found 6 rows with a different outcome (e.g. butylphthalide positive; cyclosporin A, sphenopalatine ganglion stimulation, transcranial laser published as negative) and 9 rows whose targets no database supports.
- Deviation, stated plainly: the open decisions about the list (which labels count as failed; which target sources count) were taken AFTER a provisional H4 number had been seen (1 Dec). The registration required the list to be fixed before the analysis. Therefore no definition is privileged and H4 is reported for all nine (`pipeline/h4_spec_p1.py` -> `meta_out/H4_SPEC.csv`; p1_meta.geneset_test, 10,000 draws, same seed as before).
- Result (animal brain all phases vs human brain all phases; r in the target set | mean of random sets (95% range) | one-sided p for LOWER):
  - failed, both readers agree, database targets: mouse 0.45 | 0.35 (0.14-0.54) | 0.85; rat 0.45 | 0.33 (0.12-0.53) | 0.88 (24 agents, 87 / 84 genes)
  - failed, targets found by both readers: mouse 0.46 | p 0.86; rat 0.47 | p 0.90
  - failed, database or review-stated targets: mouse 0.47 | p 0.90; rat 0.49 | p 0.95
  - failed by reader A / by reader B: mouse 0.48 | p 0.91; rat 0.48 | p 0.94 (both)
  - review wording "failed": mouse 0.54 | p 0.98; rat 0.55 | p 0.99.  "failed or neutral" (the provisional run, reproduced): mouse 0.53 | p 0.98; rat 0.54 | p 0.99
  - every agent tested (147 / 145 genes): mouse 0.56 | p 0.998; rat 0.55 | p 0.998
  - positive in trials (12 genes, descriptive only): mouse 0.43, rat 0.09.
- Verdict: H4 not supported in any definition; in every definition the estimate lies above the mean of random sets. With database-only targets it is inside the 95% range of random sets, so "higher than random" is not claimed.
- Fig 5 rebuilt (5 panels: trial outcomes of the 107 agents, null distributions, all nine definitions, target-gene scatter, agreement by stroke model and time). Agents missing from the 107 that the readers found in primary sources (e.g. MLC601, methylprednisolone, loberamisal, sipatrigine, naloxone) are listed in the two NOTES files; they were not added, because the registered list is review-anchored.

## 2026-12-01 (night) Prior-work search and two exploratory checks added because of it
- Prior work (`PRIOR-WORK-AND-FIGURE-PATTERNS-2026-12-01.md`, 115 logged queries on PubMed and Europe PMC, 65 abstracts and 25 full texts read by an AI agent): PMID 37337154 (2023) is already a cross-species meta-analysis of 34 public stroke brain datasets and reports 74% male-only datasets. So this study must not be called the first cross-species stroke transcriptome meta-analysis, and the male bias is not a new finding in kind. Not found elsewhere: a noise-corrected animal-human agreement estimate with a matched-size benchmark, blood beside brain, a meta-regression of agreement, an age map of expression datasets, a failed-drug-target test.
- EXPLORATORY, not registered (`pipeline/extra_p1.py`): (1) agreement under different gene-selection rules, mouse / rat vs human brain: all genes (registered measure) 0.35 / 0.33 (62% / 60% same direction); genes significant in the animal 0.46 / 0.48; significant in human at uncorrected p < 0.05 0.61 / 0.60; significant in both 0.69 / 0.74 (82% / 91% same direction; 587 / 338 genes); no gene reaches FDR < 0.05 in human. (2) composition check: with all cell-type marker genes removed 0.31 / 0.29; marker genes only 0.41 / 0.39. (3) Shared stroke genes named in earlier papers: 8 of 15 are in the core set (TIMP1, LCN2, ATF3, MAFF, CEBPA, MYC, RELB, CD44); HSPA1A, CXCL1, CCL3, CXCL5 have no one-to-one rodent orthologue in our mapping; FOS, MMP2, GAP43 are not in the core.

## 2026-12-01 (late) Study-flow numbers re-derived; non-GEO datasets stated as not analysed; drug list checked by the author
- Flow re-derived from the files (`PRISMA-COUNTS-FINAL-2026-12-01.csv`): 180 GEO datasets with a valid comparison (244 comparisons) -> 35 comparisons from 29 datasets removed at quality review -> 153 datasets, 209 comparisons. The first Fig 1a draft labelled 333 as "datasets with a stroke vs control comparison"; that was wrong (333 = 231 transcriptomic + 102 other molecular layers at screening) and is corrected.
- Deviation not stated clearly before: the 18 eligible mouse and rat datasets that exist only outside GEO (ENA, China GSA, OMIX; screen of 16 Nov) are NOT in the analysis. The log does not record a decision to drop them; they were never carried through differential expression (raw data about 1.3 TB). All eligible human and primate datasets are GEO datasets. Stated as a limitation in the manuscript.
- Drug list: on 1 Dec 2026 Abdullah stated that he checked the final drug list (`h4/H4_FINAL.csv`) and found it correct. Recorded as his statement; the manuscript now says the list was checked by the author.
- Species silhouettes for the figures: PhyloPic, public-domain or CC0 only (`ICON-CREDITS-2026-12-01.csv`). The icons used in the first Fig 1 (November) had no recorded source and are no longer used. Brain and blood symbols are drawn in the figure code.

## 2026-12-01 (end of day) Figures final draft (v3) and manuscript v2
- Fig 1 rebuilt: flow as chevrons with re-derived numbers (1,844 -> 1,011 -> 180 datasets / 244 comparisons -> 153 -> 209); tree with PhyloPic silhouettes (public domain); brain and blood symbols drawn in code; thin bar segments now labelled (female only: 1 mouse + 1 rat dataset; aged only: 1 mouse dataset; several groups with some aged: 5 mouse + 2 rat). All panel numbers were checked against the files: comparisons by species and tissue sum to 209; sex counts sum to 141; rodent age counts to 138; platforms to 153.
- New Fig 6: circular map of all 2,534 core genes (rings: mouse, rat, macaque, human pooled log2FC; outer ring: cell-type marker membership, 1,129 genes; named genes chosen by rule: four-species, human-supported, smallest human p, at least 2.4 degrees apart). Descriptive display of CORE_GENES_brain.csv, no new test.
- Fig 2a/b: species silhouettes added. Fig 5d shading verified by pixel colour (only the two same-direction quadrants are shaded).
- Manuscript v2 (`MANUSCRIPT-DRAFT-v2-2026-12-01.md`, 20-page PDF with 12 figures): study flow corrected, non-GEO datasets stated as not analysed, author check of the drug list stated, Fig 6 and image credits added.

## 2026-12-01 (final draft v3)
- Fig 1: branch points labelled in Mya with a note; brain/blood key spaced; platform pictograms drawn in code. Fig 4 rebuilt: panel a is now a table-like forest (reference level, n and estimate with 95% CI written per row; dot size by n), panels b-f rearranged. Fig 6: species silhouettes beside the ring names. No number changed.
- Manuscript v3 (`MANUSCRIPT-DRAFT-v3-2026-12-01.md`, 21-page PDF): adds agreement by time phase (mouse acute 0.30, subacute 0.31, chronic 0.28 vs human brain; rat 0.30, 0.30, chronic 0.24 from one dataset) and states that functional recovery was not studied.
- Supplementary Tables S1-S10 as CSV (`pipeline/supp_tables_p1.py`; S1 checked: 209 comparisons, 153 datasets); S2 = this log.

## 2026-12-01 (late) Decision on the non-GEO datasets
- Abdullah decided (his words: "remove those, we don't need those data set") that the 18 eligible mouse and rat datasets held only outside GEO stay out of the analysis. Reason given to him and accepted: about 1.3 TB of raw data, rodent only, would not change the human side. Stated in the manuscript as a limitation. The recovery-phase gene analysis is also not added (one rat chronic dataset, human timing unknown).

## 2026-12-02 Independent AI review and manuscript v4
- `REVIEW-AI-PANEL-2026-12-01.md`: number audit (about 150 numbers; 10 mismatches or inconsistencies, 12 not traceable in the log), claim audit, protocol departures. All text-only "must fix" items applied in `MANUSCRIPT-DRAFT-v4-2026-12-02.md`: "same sign" wording and the 62% background rate; blood "could not be measured"; H3 "not testable" (rodent phase matching is exploratory, not a test of H3); marker enrichment used the top 1,000 markers; 131 of 132 datasets in the regression; new Methods paragraph on departures from the registered plan (raw correlation reported first although the corrected one was the registered primary outcome; no two-human-reviewer screening; GSE199819; registered analyses not reported; H1 panel seen before Amendment 1).
- Kept: H1 mouse interval -0.78 (value printed from H1_SECONDARY.csv on 1 Dec; the log line said -0.79, a rounding difference to re-check in the file).
- Not done from the review: leave-one-human-dataset-out values for the headline correlation; journal scout (blocked by the device quota).

## 2026-12-02 Reference check
- All 25 references checked (`REFERENCE-CHECK-2026-12-02.md`): 24 PubMed records fetched by ID (details in the list are copied from PubMed), 1 bioRxiv preprint. Three citation uses did not match the cited abstract and were changed in manuscript v4. Items resting on full text read by an AI agent (Rust 2023 male bias; Weber 2025 value 0.43), the preprint and Flynn 2021 still need a human look.

## 2026-12-02 Manuscript v5
- AI-use statement reduced to one sentence in the Declarations (agreed with Abdullah after he first asked to remove it entirely; removal was declined because the OSF protocol already states the AI role and journals require disclosure). Five verified references added (27213359, 42643640, 32553170, 36707762, 30581599): 30 references.

## 2026-12-06 - Exploratory analyses added after the first author's internal review (not registered)
- Trigger: Abdullah's 2.5-hour review of manuscript v5 (Apple Note "IDEA", 46 points). Decision (his, 6 Dec): keep the OSF registration (kmj4n) and both amendments unchanged; everything below is exploratory, labelled so, run after all registered results were known, and changes no registered result.
- Analyses (scripts pipeline/explore6_a_p1.py, explore6_b_p1.py, explore6_c_p1.py, explore6_c2_p1.py; figures figs_explore6_p1.py; outputs PC research-data\explore6; new env research-data\envs\p1x with scanpy 1.12.6, omnipath 1.0.12):
  1. Why the human profile is weak: between-dataset agreement within species (human pairs median 0.12, mouse 0.15, rat 0.15); 3-dataset mouse subsets (reliability 0.31 vs human 0.19; agreement with rat 0.72 -> 0.42, with human 0.35 -> 0.22).
  2. Permanent vs transient MCAO: no clear difference (mouse Fisher-z difference 0.05, -0.03 to 0.11; rat -0.04); pooled profiles agree at 0.71.
  3. Recovery phase (mouse): first version (FDR in both phases) was wrong because no chronic gene reaches FDR < 0.05 (14 datasets); replaced by v2 (kept fraction of acute change): 490 persistent up, 82 resolving up, 145 late up (ECM/EMT, collagens).
  4. Regulators/pathways: CollecTRI + ulm (re-implemented), PROGENy per dataset, STRING v12 hubs. NF-kB/AP-1/STAT lead in rodents; per-dataset NF-kB/TNFa/JAK-STAT positive in all 3 human datasets; pooled human TF level at chance (49%).
  5. Single-cell GSE174574 (also one of the 94 mouse inputs): automatic labels mislabelled clusters 4, 7, 11; labels hand-checked against top genes and fixed in the script (applied only if cluster sizes match). 69% of up core genes peak in immune cells (34% of all genes); change mostly inside cells (10% composition-driven). Neurons not recovered.
  6. Reactive astrocytes (Liddelow 2017, Zamanian 2012 sets): all 12 pan-reactive genes up in mouse and rat.
  7. Drug targets: failed-agent targets change in rodents more often than all genes (35% vs 22% robust), 86% same direction in human; 13/47 top down-network hubs are tested targets vs 5/68 up (OR 4.8, p = 0.004).
- Manuscript v6 (MANUSCRIPT-DRAFT-v6-2026-12-06.md): full explanatory rewrite (subagent), Table 1 sample counts, Table 3 software (fixes v5 error: counts ran with PyDESeq2, not R DESeq2), 73 references, abstract cut to 249 words, Fig. 7 + Supplementary Fig. S7, Supplementary Tables S12-S14.
- Found while rewriting, OPEN: the 1,011 screened records = 922 GEO + 27 ArrayExpress + 62 mined accessions, so 795 mined accessions and 38 of 65 ArrayExpress studies were never screened and no file says why the 38 were left out; MASTER_DATASET_DECISIONS.csv (536 EXCLUDE, 31 CHECK) does not match the 678 exclusions in PRISMA-COUNTS.csv. Must be resolved before submission.
- 6 Dec, later: the screening gap was closed by a title/summary screen of the 833 never-screened records (SCREENING-GAP-RECONCILIATION-2026-12-06.md): 0 of 615 mined GEO series eligible; 2 eligible non-GEO datasets (E-MEXP-2547 mouse MCAO; PRJNA472446 rat transient ischaemia), 6 unresolved; 14 mined SRA/BioProject records were GEO mirrors already screened. Eligible non-GEO not analysed: 18 -> 20. One reviewer (AI-assisted); a human check of the 8 eligible/unresolved decisions is still needed.

## 2026-12-06 (night) - Correction: eligible non-GEO datasets not analysed are 19, not 20
While building the final Supplementary Table S11 (make_s11_p1.py), SRP148632 - counted on 6 Dec as a newly eligible rat dataset - turned out to be the SRA accession of PRJNA472446, which was already ELIGIBLE in the non-GEO screen of 16 Nov 2026. The post-review screen therefore found one new eligible dataset (E-MEXP-2547), not two, and the total of eligible datasets held only outside GEO is 19 (18 + 1). Manuscript v7 corrected in Methods, Results and the notes. Unresolved records needing a human decision: 6 from the 6 Dec screen and 16 from the first screen (7 from the 16 Nov non-GEO screen and 9 records marked CHECK in the master decisions), all listed in Table_S11_screening_decisions.csv. No analysed result changes.

## 2026-12-06 (late night) - Screening completed: no record left unresolved except one; counts updated

- The 22 records still marked unresolved, plus 18 ArrayExpress records that were eligible at the first screen but never followed up, were decided from public metadata (SCREENING-22-RESOLVED-2026-12-06.csv: one AI-assisted reviewer, evidence links per record; a human check of a sample is still advised).
- Result: 10 more eligible datasets held only outside GEO (9 mouse or rat; 1 human white-blood-cell dataset, E-MTAB-2312, 6 stroke vs 6 healthy, non-obese arms). GSE202518 was found to be already analysed (row removed from S11). PRJNA1110725 (rat) stays unresolved: only its authors can map groups A/B/C. CRA006645 and CRA006677 are copies of PRJCA009100.
- None was analysed (internal reviewer: no new analyses). Text, Fig. 1a, Supplementary Fig. S8 and Table S11 now use the per-record counts of Table S11: first screen 1,011 = 709 excluded + 302 eligible (94 other molecular layers, 208 transcriptomic = 180 GEO with a valid comparison + 27 outside GEO + 1 unresolved); after the review 829 records (not 833: 4 mined accessions were ArrayExpress studies already found by the search), 827 not eligible incl. 18 copies, 2 eligible outside GEO. Eligible but not analysed: 29 (28 rodent, 1 human blood).
- The exclusion reasons of 11 Nov (678 records) are superseded: the per-record table counts each record once with one reason, and moves the 129 GEO records whose sample labels gave no valid comparison (Nov 2026 check) into "no usable comparator".
- Decision for the authors: analyse E-MTAB-2312 (one small human blood dataset) or leave it as a stated limitation (current text).

## 2026-12-07 (night) - Independent review (Fable 5.2) and the fixes that followed

- MANUSCRIPT-DRAFT-v8-2026-12-07.md = v7 + 92 logged edits (FABLE-REVIEW-2026-12-07.md: numbers 6, figure/table references 13, claims 45, wording 23, journal items 5). Number errors corrected against the result files: Table 1 caption (four datasets gave brain and blood; one gave mouse and rat), meta-regression 131 datasets (not "131 of 132"), single-cell total change 0.78, rodent pathway t values now the per-dataset means that Fig. 4c shows (B_PROGENY_BY_STRATUM.csv), anndata 0.13.5.
- Age class: GSE142361, GSE145265 and GSE196266 have 18-month-old animals, stored as 78 weeks and so classed just under the registered cut-off (aged >= 18 months = 78.21 weeks). Corrected to "multiple groups: young to aged" in meta/DATASET_COVARIATES.csv (PC; backup .bak_20261207). The meta-regression codes every multi-age dataset as "mixed", so no statistical result changes; Fig. 1e, Supplementary Fig. S6, Table S1 and the count of rodent datasets with aged animals (8 -> 11) change.
- Figures 1c and S8b took the time phase from DE_INDEX.csv (phase at the DE run); the analysis uses ANALYSIS_SET.csv, where five phases had been corrected later (e.g. GSE186798 human brain = chronic). Both figures now read ANALYSIS_SET.csv.
- Table S15 gains two sheets so that every exploratory number in the text is in a table: C_TRAJECTORIES (marker and gene-set means by phase, Supplementary Fig. S7d) and B_PROGENY_BY_STRATUM (per-dataset pathway values, Fig. 4c).
- Table S2 rows 5, 10, 12 and 14 aligned with the reviewed text. Title now says "systematic review" (PRISMA item 1); heterogeneity (median I² by stratum, STRATA.csv) reported in Results (PRISMA 20b).

## 2026-12-07 (night) - E-MTAB-2312 analysed as a sensitivity analysis (author's request)

- The author asked for the one eligible human dataset held outside GEO to be analysed rather than reported as a limitation. E-MTAB-2312 (ArrayExpress; human white blood cells; Illumina HumanHT-12 v4): stroke 6 vs healthy 6, both without obesity (SDRF arms; obese arms not used); phase not stated.
- Same steps as a GEO array (`pipeline/sens_emtab2312_p1.py`): submitter-normalised values, GEO2R log rule, Gate 2 QC (medians within 0.40 log2; no intensity or PCA > 3 SD outlier; XIST/RPS4Y1 agree with the recorded sex in 12 of 12), limma with joint quantile normalisation (0 probes at FDR < 0.05), probes mapped with the GEO annotation GPL10558 (probes with more than one gene dropped; 20,748 human genes), blood-only pooling into `sens_blood_with_EMTAB2312/`. Files and checksums: `research-data\sens_emtab2312\raw\SHA256SUMS.txt`.
- Result: human blood profile of 10 datasets; mouse blood vs human blood r = -0.130 (main -0.135), rat -0.084 (main -0.086); human blood reliability 0.089 (0.087). E-MTAB-2312 agreed with the other human blood datasets at r = -0.04 to 0.24 (median pairwise r among human blood datasets 0.069 with it, 0.061 without). The blood conclusion is unchanged.
- Kept out of the main analysis because it was found after the results were known (Table S2 row 15). Fig. 1a, Supplementary Fig. S2 and S8, Tables S2, S6b and S11 and the text were updated.

## 13 December 2026 - corrections after the second-person checks (OSF Amendment 4; rule at the time of writing: these accession numbers are not shown to the second reviewer before the full second screening is finished)

- Rule: Amendment 3 ("all corrections are logged, and any correction that changes an analysed value is propagated to all results"). Agreement with the second reviewer is still computed against the first decisions frozen on 10 December 2026.
- Restored after the check of the 35 removed comparisons: GSE56267_p1 (human brain; NCBI-generated gene counts, no author count table), GSE106294_p1, GSE301448_p1 (mouse brain), GSE199066_p1, GSE211253_p1 (rat brain). Still removed: GSE23162_p1 and _p2 (all animals Gpx1-/-), GSE5902_p1 (dye and group cannot be separated), GSE270766_p4 (median pairwise r 0.296, limit 0.5).
- Added, wrongly excluded at screening (found in the 10% screening check): GSE178439_p1 (rat hippocampus, 4 vs 4, 7 d; protein-coding probes of an array filed as non-coding-RNA only), GSE223714_p1 (mouse cortex endothelial RiboTag, 4 vs 4, 1 d), GSE266033_p1 (mouse hippocampus, 3 wild-type pairs, 7 d, pseudobulk).
- Corrected: GSE112348_p1 (Cufflinks gene ids CUFF.n differ between files and had been read as zero; genes now mapped by transcript id), GSE294912_p1 (paired by mouse, as decided on 16 November), GSE136405_p1 (phase acute: 1 h MCAO + 6 h reperfusion), GSE106680_p1 (comparator sham).
- Effect (209 -> 217 comparisons, 153 -> 161 datasets): mouse-human r 0.352 -> 0.442, rat-human 0.330 -> 0.426; core genes 2,534 (75.9%) -> 2,980 (82.2%); without GSE56267 75.2%. H1, H2, H4 not supported before and after. Held-out validation: not replicated with the split of 9 December; replicated only with the split recalculated. Files: ~/stroke-transcriptome (D_final, BEFORE_AFTER.csv, D_FINAL_STRESS.csv).
- Drug-label check (Task C, registered in Amendment 3 as a check by a second person): The second person labelled 51 of 67 treatments (42 agree, 82.4%, kappa 0.69). The other 16 could not be opened (network) and, by the author's decision of 13 December 2026, were not sent back. They were read again by Claude from the PubMed abstracts, not blinded; this is NOT a second-person check and is reported as a departure (15 of 16 the same; tirilazad no_benefit -> harm, still "failed"). Targets were not checked by a second person (1 of 67). Sensitivity with the second person's labels: H4 not supported (targets 0.63 vs 0.44 random in mouse, 0.61 vs 0.42 in rat; p lower 0.99). Files: p1-rerun/returns/TaskC_16_second_pass_by_Claude_13Dec.csv, p1-rerun/H4_labels.
- Full second extraction (Amendment 4, "Every analysed dataset is extracted a second time"): will NOT be done, by the author's decision of 13 December 2026, after the amendment had been approved and before any such extraction had started. The second-person extraction check stays the registered 10% sample of Amendment 3 (21 comparisons, 147 fields, 76.2% agreement before consensus; errors found on our side were corrected). To be stated in Methods and limitations.

## 2026-12-13 (evening) — Final analysis data set and what was not done
- **Second extraction of every comparison by a person (planned in Amendment 4): not done** (decision of the first author). In its place: the blinded 10% sample (21 comparisons, 147 fields) and an AI-assisted re-reading of the sample groups, pairing and phase of every analysed comparison against the archive records. Stated in Methods and Limitations.
- **Corrections from that re-reading:** sample groups of 15 comparisons, labels (phase, comparator) of further comparisons, GSE100235, GSE74052 and GSE237227 removed (only drug-treated or gene-modified animals), GSE137595 and GSE103661 removed (samples deposited twice), GSE116878_p1 merged into GSE116878_p2. Full list with before and after: Supplementary Table S16b.
- **Final data set:** 229 comparisons from 174 datasets (9 December: 209 from 153). Main results before and after: Supplementary Table S16c.
- **Validation:** the split fixed on 9 December stays the main validation; the split rule applied again to the enlarged data set is reported beside it because it was made after the first result was known (Supplementary Table S16d).
- **Self-check tolerance** in run_meta_p1.py loosened from 1e-9 to 1e-3 for strata in which genes reach the iteration limit of the REML estimator (rat blood, acute: 22 of 15,003 genes; the two implementations differ in the fifth decimal place).
- **Platform label** of GSE191183 ("bulk RNA-seq (not in GEO inventory)") set to bulk RNA-seq; the meta-regression was calculated again.
- **Sensitivity analysis with HCOP:** now keeps the genes that are one-to-one in both Ensembl Compara and HCOP (before: genes mapped with HCOP alone).
