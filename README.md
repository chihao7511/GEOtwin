# GEOtwin

GEOtwin finds samples that sit in the Gene Expression Omnibus (GEO) under more than one accession. When a laboratory deposits the hybridisations of an earlier series again as part of a larger one, the files receive new GSM numbers, and two series that look independent by accession share arrays. GEOtwin recognises such copies from a fingerprint of the raw file and reports, for a list of series, which of them overlap and which accessions to remove so that every array is used once.

The repository holds the command-line program, the scripts of the archive-wide analysis that produced the index, and the registration files in which the criteria of that analysis were fixed before each readout. The index itself (1.37 million fingerprints, GEO as of December 2026) is attached to the release.

## Installation

GEOtwin is one Python file and needs Python 3.8 or later and NumPy.

```
git clone https://github.com/chihao7511/GEOtwin.git
cd GEOtwin
pip install numpy
sh get_index.sh            # downloads and verifies the index, writes geotwin.sqlite (264 MB)
python tests/test_geotwin.py
```

## Use

### Check the series you plan to combine

```
python geotwin.py check --db geotwin.sqlite GSE14333 GSE17536 GSE17537 GSE17538 GSE39582 GSE33113 --out crc
```

```
series_1  series_2  n_1  n_2  shared_same_GSM  identical_data_different_GSM  overlap_of_smaller
GSE17536  GSE17538  177  244  177              0                             1.0
GSE17537  GSE17538  55   244  55               0                             1.0
GSE14333  GSE17536  290  177  0                172                           0.972
GSE14333  GSE17538  290  244  0                172                           0.705
GSE14333  GSE17537  290  55   0                0                             0.0
...
# 4 of 15 series pairs share samples; 344 sample pairs carry identical data under different GSM numbers
```

`shared_same_GSM` counts samples listed in both series under one accession, as in a SuperSeries and its sub-series. `identical_data_different_GSM` counts arrays whose raw file is the same although the accessions differ; these cannot be seen by comparing accession numbers. `overlap_of_smaller` is the sum of the two divided by the size of the smaller series. Here 172 of the 177 arrays of GSE17536 are arrays of GSE14333 under new accessions. The query takes a fraction of a second.

With `--out PREFIX` three files are written: `PREFIX.pairs.tsv` (the table above), `PREFIX.samples.tsv` (every pair of accessions that carry the same file) and `PREFIX.drop.tsv` (the accessions to remove so that each array is kept once, in the series released first).

### Find every series that shares arrays with one series

```
python geotwin.py partners --db geotwin.sqlite GSE28735
```

```
series    partner    n_series  n_partner  identical_data_different_GSM  share_of_series  partner_date  partner_title
GSE28735  GSE62452   90        130        90                            1.000            2016/07/01    Microarray gene-expression profiles of 69 pancreatic tumors and 61 adjacent non-
GSE28735  GSE183795  90        244        90                            1.000            2022/12/01    Microarray gene-expression profiles of 139 pancreatic tumor,102 adjacent non-tum
GSE28735  GSE78229   90        50         28                            0.311            2017/01/01    Microarray gene-expression profiles of 50 pancreatic tumors tissue from patients
```

### Look up local CEL files

```
python geotwin.py scan --db geotwin.sqlite /path/to/cel_files
```

Each `.CEL` or `.CEL.gz` file below the directory is fingerprinted and the GSM accessions and series that hold the same file are listed. This works for files that never went through GEO under the name they have locally, for instance arrays obtained from a collaborator.

## What counts as the same sample

For Affymetrix arrays the fingerprint is an 8-byte BLAKE2b digest of the numbers of columns and rows of the array and the mean intensities of its first 400 cells, rounded to one decimal. The three CEL formats (text version 3, binary version 4, Command Console) are read by one parser and give the same fingerprint for the same scan, so a file that was converted or compressed again is still recognised. A fingerprint is used only if the 400 cells hold at least 50 distinct values. Two accessions with equal fingerprints are the same scanner output: in 120 of 120 randomly drawn pairs the complete files were identical cell for cell. Equal fingerprints say that the hybridisation is the same. They do not find a second hybridisation of the same specimen, and they do not find the same patient profiled on another platform.

The index also holds two further kinds of fingerprint, which `check` and `partners` use in the same way. For array series without CEL files, per-sample raw files are fingerprinted from a fixed range of the file (lines 33–232 of text formats such as Agilent Feature Extraction, GenePix, NimbleGen and NanoString; the first 400 mean intensities or a fixed byte range of Illumina IDAT files). For RNA-seq, bulk human samples in ARCHS4 are fingerprinted by the digest of the raw counts of 6,000 genes at fixed positions of the count matrix, which recognises runs deposited twice and processed identically.

| Kind | Samples | Source |
|---|---|---|
| Affymetrix CEL | 549,483 | all human expression series in GEO with CEL files |
| Other array raw files | 90,787 | array series without CEL files cited by validation-type papers |
| RNA-seq counts | 734,197 | bulk human samples in ARCHS4 |

The index links these samples to 58,182 series and stores the public release date, platform and title of each series. Series released after December 2026 are not in it; `check` says so on standard error when a queried series is absent or when fewer than 80% of its samples have a fingerprint.

## Repository layout

```
geotwin.py         the program (check, partners, scan, build)
get_index.sh       downloads the index from the release and verifies its checksum
tests/             self-contained tests, no index or network needed
analysis/          scripts of the archive-wide analysis, as run (see analysis/README.md)
registration/      criteria fixed before each readout and the hash log (see registration/README.md)
```

`geotwin.py build` assembles the index from the fingerprint tables written by the scripts in `analysis/`; it is not needed to use the released index.

## Licence

The code is released under the MIT Licence (see `LICENSE`). The index is derived from public records of GEO and ARCHS4 and is released under CC BY 4.0.

## Citation

A manuscript describing the census of re-deposited samples and this tool is in preparation. Until it is available, please cite this repository.
