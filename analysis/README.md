# Analysis scripts

These are the scripts of the archive-wide analysis as they were run, in the order of the registration files in `../registration/`. Letters and numbers such as A1, U5a or B4 refer to the criteria registered there. Each script takes the project directory as its first argument and reads from and writes to `data/` and `results/` below it; a few launchers and the figure scripts carry the absolute paths of the server on which they were run. Raw inputs are public and are downloaded by the scripts themselves (GEO file server and E-utilities, Europe PMC, ENA, ARCHS4); the working copies amount to tens of gigabytes and are not redistributed here.

Python 3.11.15 with NumPy and pandas, and R 4.4.3 with glmnet 5.0, ranger 0.18.0, survival 3.8 and doppelgangR 1.34.0 were used.

## Run-level key and RNA-seq (U1, U3)

| Script | Purpose |
|---|---|
| `gu01_ena_dump.py` | gu01_ena_dump.py OUTDIR NWORK -- dump ENA read_run metadata (all runs) in first_public windows; resumable. |
| `gu10_series_tables.py` | gu10: per-GSE eligible sample sets (human+mouse ARCHS4) and twinned GSE pairs (exact; near D<=0.006 human). No paper-side data touched. |
| `gu11_fetch.py` | gu11: (a) GEO esummary for every GSE in geo.csv or ARCHS4-eligible: pubmed ids, type, taxon, gpl, n_samples; (b) Europe PMC validation-genre paper list + all ACCESSION_TYPE:geo papers with pubYear. |
| `gu11b_epmc_only.py` | Europe PMC part of gu11 run separately (superseded by gu11c) |
| `gu11c_epmc.py` | gu11c: same two Europe PMC queries as gu11, split by PUB_YEAR, 8 workers; a page without hitCount is an error and is retried; each year must match its hitCount. |
| `gu12_paperside.py` | gu12: U3 paper-side prevalence. D = papers citing >=1 valid pair of third-party eligible GSEs; N = those with >=1 twinned pair. |
| `gu13_u3_recheck.py` | gu13: independent recomputation of U3 (table joins, no shared code with gu12) + funnel of the denominator. |
| `gu20_ena_key.py` | gu20: U1 (report only). Experiment-level key (tax, layout, sum reads, sum bases); cross-study matches; chance collisions by near-miss offsets; ARCHS4 cross-validation; comparison with Phillips prescreen. |
| `gu20a_load.py` | gu20a: ENA tsv -> integer-coded runs (12 procs) -> experiment table. Same definitions as gu20_ena_key.py. |
| `gu20b2_rates.py` | gu20b2: same quantities as gu20b, sort-based numpy. key=(tax,paired,reads,bases); near-miss offsets estimate chance collisions among fixed-length experiments. |
| `gu20b_rates.py` | gu20b: cross-study key matches, chance collisions from near-miss offsets (fixed-length), rates by strategy/year. Report only. |
| `gu20c_archs4.py` | gu20c: does the metadata key agree with count-level twins in ARCHS4 human? Report only. |

## Affymetrix fingerprints and paper-side incidence, first round (A1, A2)

| Script | Purpose |
|---|---|
| `gu30_scope.py` | scope of A1: Affymetrix platform list and the series cited by validation-type papers |
| `gu30b_series.py` | series table for A1 |
| `gu31_cel.py` | gu31: filelists -> CEL list -> partial download -> fingerprint of first 400 cell means. resumable. usage: P NCONN [LIMIT] |
| `gu31p_probe.py` | throughput probe for partial CEL downloads |
| `gu32_a1.py` | gu32: A1 readout. gates G-a, G-c; A1 rate; report-only breakdowns; writes pairs for G-b and papers for A2. |
| `gu33_gb.py` | gu33: G-b. up to 60 cross-series twins (one per series pair), full CEL download, all-cell comparison. |
| `gu34_chain.sh` | launcher: A1 fingerprints, readout and gate checks in sequence |
| `gu35_recheck.py` | gu35: independent A1 recompute (pandas joins, no shared code with gu32). |
| `gu36_a2.py` | gu36: A2 sample (seed fixed) + full-text contexts for manual reading. |
| `gu39_sel.py` | selection of twin pairs and candidate negatives for U4/U5 |

## Declarations, similarity-based detection and effect on validation (U4, U5)

| Script | Purpose |
|---|---|
| `gu40_matrix.py` | gu40: download GEO series matrices for all series in twin pairs + candidate negatives; resumable. |
| `gu40h_b10.py` | gu40h: header-only fetch of all series matrices (stream until table begins). |
| `gu40h_b4.py` | gu40h: header-only fetch of all series matrices (stream until table begins). |
| `gu40h_header.py` | gu40h: header-only fetch of all series matrices (stream until table begins). |
| `gu40m2_matrix.py` | gu40: download GEO series matrices for all series in twin pairs + candidate negatives; resumable. |
| `gu40m_matrix.py` | gu40: download GEO series matrices for all series in twin pairs + candidate negatives; resumable. |
| `gu40s_order.py` | download order for series matrices |
| `gu41_parse.py` | gu41: parse series-matrix headers (all) and matrices (needed) -> data/hdr_full.jsonl, data/mat/*.npz |
| `gu41b_index.py` | index of parsed series matrices |
| `gu42_declared.py` | gu42 U4a: public declaration of overlap for all twin series pairs. |
| `gu43_md5.py` | gu43 U4b-2: MD5 of decompressed CEL files for the 60 G-b twin pairs (DupChecker-style check). |
| `gu44_h2h.R` | gu44 U4b: head-to-head on submitter matrices |
| `gu45_null.R` | gu45 U5a: random patient-level labels; as-published vs de-duplicated external validation |
| `gu46_survfields.py` | survey of survival fields in GEO sample records (input to gu47) |
| `gu47_surv.py` | gu47 U5b: hard-coded survival label mapping -> data/surv.tsv (gsm, gse, end, time, event). OS and REL (relapse class). |
| `gu48_u5b.R` | gu48 U5b: survival, as-published vs de-duplicated external validation on the same validation samples |
| `gu49_chain.sh` | launcher: U4/U5 in sequence |
| `gu50_disease.py` | gu50: report-only breakdown of A1: disease groups (keyword on GEO series titles/summaries), concentration, exposure, submitter relation. |
| `gu51_h2h_detail.R` | gu51: report-only detail of U4b (no new criteria): per-pair recall, FP provenance, missing pairs |
| `gu52_null_noscreen.R` | gu45 U5a: random patient-level labels; as-published vs de-duplicated external validation |
| `gu53_u5_report.R` | gu53: report-only summaries of U5a/U5b (no new criteria) |

## Second batch: model families, pooling, archive-wide census, tool checks, published models (B1–B8)

| Script | Purpose |
|---|---|
| `gu60_enum.py` | gu60: enumerate all human GEO series with CEL supplementary files (eutils gds). usage: P |
| `gu61_cel_all.py` | gu31: filelists -> CEL list -> partial download -> fingerprint of first 400 cell means. resumable. usage: P NCONN [LIMIT] |
| `gu62_b1_null.R` | gu62 B1/U5a: model families under random patient-level labels (60 directed pairs, seed 20261225) |
| `gu62b_b1_null_rev.R` | gu62 B1/U5a: model families under random patient-level labels (60 directed pairs, seed 20261225) |
| `gu63_b1_surv.R` | gu63 B1/U5b: survival model families, as-published vs de-duplicated; plus report-only gene-level replication |
| `gu64_b23_null.R` | gu64 B2 (pooled cohort) + B3 (parallel-cohort replication) under random patient-level labels |
| `gu65_cel_full.py` | gu65 B6: full CEL download for 12 pre-specified pairs, uniform log2 + quantile normalisation, 20,000 random cells. usage: P NCONN |
| `gu66_b6_h2h.R` | gu66 B6: (A) head-to-head after uniform reprocessing from CEL (12 pairs); (B) report-only: relaxed doppelgangR thresholds on submitter matrices |
| `gu67_b4.py` | gu67 B4: archive-wide Affymetrix fingerprint readout. Gates, archive-side rates by year, twin series pairs, paper-side incidence (all papers / validation-type). usage: P |
| `gu67c_b4_cons.py` | gu67 B4: archive-wide Affymetrix fingerprint readout. Gates, archive-side rates by year, twin series pairs, paper-side incidence (all papers / validation-type). usage: P |
| `gu68_gb2.py` | gu68 B4 gate G-b: full-array comparison for 60 newly sampled fingerprint-identical pairs. usage: P |
| `gu69_b4_declared.py` | gu69 B4: public declaration rate for archive-wide twin series pairs (same rules as U4a). |
| `gu70_chain.sh` | launcher: second batch in sequence |
| `gu71_b8.py` | gu71 B8: recompute printed models on duplicated vs new samples of their validation series (report only). |
| `gu71b_b8_brca.py` | gu71b B8 add-on: n43 ten-gene breast formula on GSE17705 (validation set III), duplicated (also in GSE6532/GSE4922 GPL96) vs new arrays. report only. |
| `gu72_b5.py` | gu72 B5: tool checks (report only). (1) fingerprints recomputed from whole local CEL files vs index; (2) replay of all 8,895 validation-genre papers through the tool's pairwise logic, timing and agreement with A1; (3) A2 60 papers: tool max overlap vs the manually recorded one. |
| `gu73_gc_diag.py` | gu73: diagnostics for the failed scan-time gate (report only). usage: P |
| `gu74_plan_numbers.py` | gu74: descriptive numbers for the figure plan (report only): archive-wide pair annotation (disease, shared contributor), paper-side by year / disease / journal / number of series, concentration, example cluster and example paper. |

## Third and fourth batches: other platforms, declarations and co-use, published record (B9, B10, C1–C5, D1)

| Script | Purpose |
|---|---|
| `gu80_matfp.py` | gu80: value fingerprints from series matrix files (first 3000 data rows, 30 blocks of 100). resumable. usage: P LIST OUT NCONN |
| `gu81_b9.py` | gu81 B9: matrix-value twins. M1 calibration on Affymetrix (precision vs CEL fingerprint), M2 recall vs CEL twin pairs, application to non-CEL arrays, M3 sample for full-matrix check, paper-side incidence. usage: P |
| `gu82_epmc_abs.py` | gu82: Europe PMC abstracts for the 28,593 papers (C1) and full-text phrase hits (C3). resumable. usage: P |
| `gu83_c2.py` | gu83 C2: does a declared relation on GEO reduce co-citation of twin series pairs? usage: P |
| `gu84_c1.py` | gu84 C1: do abstract-reported AUC / C-index values rise with sample overlap? C3: awareness. usage: P |
| `gu85_flist.py` | gu85: supplementary file lists of the non-CEL array series (all per-sample files). resumable. usage: P LIST OUT NCONN |
| `gu86_rawfp.py` | gu86: per-sample raw-file fingerprints for non-CEL array series (text raw files and Illumina IDAT). resumable. usage: P NCONN |
| `gu87_b10.py` | gu87 B10: raw-file twins on non-CEL array series. Gate R2 (within-series identical), twin pairs, sample for gate R1, paper-side incidence. usage: P |
| `gu88_r1.py` | gu88 gate R1: whole-file comparison of sampled raw-file twin pairs. usage: P |
| `gu89_b10_annot.py` | gu89: annotate non-CEL raw-file twin pairs (platform maker), and combined paper-side incidence across array platforms. report only. usage: P |
| `gu90_fulltext.py` | gu90: Europe PMC full-text XML for candidate papers; condensed passages; outcome-blind prefilter. usage: P |
| `gu92_c5.py` | gu92 C5: nominal vs unique sample size per paper (assuming every cited series is used in full). report only. usage: P |
| `gu93_d1.py` | gu93 D1: public declaration rate for non-Affymetrix raw-file twin series pairs (same rules as U4a). report only. usage: P |
| `gu94_index_raw.py` | gu94: add non-Affymetrix raw-file fingerprints to the tool index (kind='raw') and replay the non-Affymetrix validation-type papers through the index. usage: P |
| `gu95_c4.py` | gu95 C4: within-paper contrast of reported validation performance, overlapping vs clean validation series. usage: P |
| `gu96_c4_post.py` | gu96: C4 post-readout diagnostics (report only, written after the primary readout). usage: P |

## Figures, tables and numbers

| Script | Purpose |
|---|---|
| `gf01_fig4_examples.R` | gf01: per-sample / per-gene values for the example panels of Fig. 4 (a, e, g); same code path and seeds as gu45 / gu64, no new criteria |
| `gf02_fig5_coxz.R` | gf02: per-gene Cox z in training series vs validation series (all arrays / new arrays only); same code path as the report-only part of gu63 |
| `gf03_fig5_b8boot.py` | gf03: bootstrap intervals for the published-model recomputation (same code as gu71 / gu71b, intervals only) and array membership of three ulcerative colitis series |
| `gf04_fig4.py` | Fig. 4: random labels under three ways of using a twin pair (external validation, pooled cohort, parallel cohorts) |
| `gf05_fig5.py` | Fig. 5: real outcomes, published models and the published record |
| `gf06_fig1_data.py` | gf06: per-series tables for Fig. 1 (same definitions as gu67c for Affymetrix; index-based for the other platforms) |
| `gf07_fig1.py` | Fig. 1: duplication in the archive |
| `gf08_fig2.py` | Fig. 2: incidence and use in the literature |
| `gf09_fig3_twincor.R` | gf09: per-twin correlations behind Fig. 3 (same preprocessing as gu66/u4b): author-processed matrices for the 59 positive pairs; before/after uniform reprocessing for the 12 pairs of B6 |
| `gf10_fig3.py` | Fig. 3: declarations do not prevent co-use, and correlation-based detection misses duplicates in submitter-processed matrices |
| `gf11_fig6_data.py` | gf11: tables behind Fig. 6 (tool): example paper, index composition, replay through the tool, query time, most-cited twinned series |
| `gf12_fig6.py` | Fig. 6: the GEOtwin index and command-line check |
| `gf14_s1.py` | Fig. S1: validation of the fingerprint, process results and negative results |
| `gf15_check47.py` | consistency check of the replay of papers through the tool (Fig. 6) |
| `gm01_nums.py` | numbers quoted in the text, recomputed from the result tables |
| `gm02_c4_verbatim.py` | gm02: are the extracted C4 values printed in the source text, and how near to the series accession? usage: P |
| `gm03_tableS1.py` | gm03: Table S1 (twin series pairs) as an Excel file. usage: P OUT.xlsx |
| `gtfig.py` | shared plotting helpers for the figure scripts (page geometry in mm) |

## Shared helpers

| Script | Purpose |
|---|---|
| `lib.R` | shared R functions |
| `pk.py` | prints the sample characteristic fields of selected series (used when writing the survival label mapping of gu47) |
