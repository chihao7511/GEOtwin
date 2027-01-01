# Registration files

Every threshold, sampling frame, seed and decision rule of the analysis was written down before the corresponding readout, in ten dated files. When a file or an analysis script was written or changed, its SHA-256 hash was appended to a log together with a note on what had and had not been looked at by then.

The original registration files are in Chinese. The files `01_…_en.md` to `10_…_en.md` are English renderings of them, one per original and in chronological order. Data, definitions, thresholds, seeds, gates and decision rules are rendered in full, including the notes added later and the criteria that were not met; remarks on publication planning are left out. The originals are available from the authors.

| File | Original | Content |
|---|---|---|
| `01_UPGRADE_20261220_en.md` | `PREREG_GEOTWIN_UPGRADE_20261220.md` | paper-side incidence for RNA-seq (U3), run-level key (U1), trigger for arrays |
| `02_A1_20261222_en.md` | `PREREG_GEOTWIN_A1_20261222.md` | CEL fingerprint, gates, incidence among validation-type papers (A1), use in full text (A2) |
| `03_U4U5_20261222_en.md` | `PREREG_GEOTWIN_U4U5_20261222.md` | declarations (U4a), existing tools (U4b), random labels and survival (U5) |
| `04_U5_AMEND1_en.md` | `PREREG_U5_AMEND1.md` | univariable screening before LASSO as main definition |
| `05_PHASE2_20261225_en.md` | `PREREG_GEOTWIN_PHASE2_20261225.md` | model families, pooled and parallel cohorts, archive-wide census, tool, reprocessing, second reader, published models (B1–B8) |
| `06_PHASE2_AMEND1_en.md` | `PREREG_PHASE2_AMEND1.md` | failed scan-time gate and the conservative definition |
| `07_PHASE3_20261228_en.md` | `PREREG_GEOTWIN_PHASE3_20261228.md` | series-matrix fingerprint for other arrays (B9) |
| `08_PHASE3_ADD_C_en.md` | `PREREG_PHASE3_ADD_C.md` | reported performance in abstracts (C1), declarations and co-use (C2), awareness (C3) |
| `09_PHASE3_B10_en.md` | `PREREG_PHASE3_B10.md` | raw-file fingerprint for other arrays (B10) |
| `10_PHASE4_20261229_en.md` | `PREREG_GEOTWIN_PHASE4_20261229.md` | within-paper comparison (C4), nominal and independent sample size (C5), declarations on other arrays (D1) |

`hash_log.txt` is the log in its original order: hash lines and time stamps (Hawaii time) are verbatim, and the notes, which were written in Chinese, are given in English after a `#`. A path that appears more than once was changed between the entries.

`released_files.tsv` compares the last logged hash of every path with the file in this repository. Of the 66 logged code files, 62 are byte-identical to their last logged version. Four (`gu71_b8.py`, `gu72_b5.py`, `gu92_c5.py`, `gu95_c4.py`) were edited after their last entry without a new entry; the table gives the hash of the released version. Two logged result files, the record of the full-text reading and the extraction of reported performance, are not distributed here.
