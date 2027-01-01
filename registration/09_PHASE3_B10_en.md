# Third batch, additional criterion B10: per-sample raw-file fingerprints for arrays other than Affymetrix

English rendering of `PREREG_PHASE3_B10.md`. Registered on 28 December 2026, before any file was fetched.

B9 (numerical fingerprint of series matrices) has been read: calibration gate M1 98.36% against a limit of 99%, not passed, so that batch is void as registered; recall is only 15.3% (133 of the 883 CEL twin series pairs recognised). Report only: 83 pairs among series without CEL files and an incidence of 1.93% among validation-type papers (75/3,877); the same measure gives only 2.47% on Affymetrix (222/8,982, where the CEL fingerprint gives 21.0%). The 50 discordant sample pairs of M1 agree in 27–30 blocks of the matrix and differ in CEL file format and scan time (CEL files exported again from the same hybridisation); the verdict is not changed.

B10 uses evidence of the same grade as CEL files: the per-sample raw files in GEO themselves.

Scope: those of the 2,660 series of `b9_noncel_series.txt` that carry per-sample supplementary files (text: Agilent Feature Extraction, GenePix gpr, NimbleGen pair, NanoString RCC and others; binary: Illumina IDAT). jpg, tif and xml files do not count.

Fingerprint: for text files the hash of lines 33–232 after decompression (200 lines; for files of fewer than 83 lines, from line 6 and at least 50 lines), not counted with fewer than 50 distinct numerical tokens; for IDAT the hash of the first 400 values of the Mean field together with the number of probes. At most two files per sample. Two samples with different accessions are raw-file twins if one file fingerprint is equal. Series pairs are defined as before. Evaluable series: samples with files make up at least 80% of the series and a valid fingerprint is obtained for at least 80% of them.

- Gate R1: 60 cross-series raw-file twin sample pairs drawn with seed 20261229; the complete files of both sides are downloaded and a pair agrees if all data lines after decompression (header lines removed) are equal line by line; at least 57/60 passes. Otherwise this batch is void.
- Gate R2: within a series, the pairs of different samples with equal fingerprints make up less than 1% of all valid samples (platforms whose fingerprint does not discriminate show up here); platforms above the limit (by main file type) are removed as a class before the readout.
- B10 main criterion: among validation-type papers that cite at least 2 evaluable series (not registered to the paper), a share ≥ 5% containing at least one raw-file twin series pair is recorded as "the problem is not confined to Affymetrix"; below 2% as "duplication at raw-file level is clearly less frequent on these platforms than on Affymetrix"; in between only the number is given.
- Report only: the share at sample level (samples with a copy in another series), series pairs by file type, whether the slide barcodes in Agilent file headers agree.

Note added before fetching, after a trial run on 60 files: the IDAT files of expression arrays are in the encrypted version 1 format, in which the Mean field cannot be read; for these files the hash of bytes 1,025–33,792 after decompression is used. Discrimination is tested by gate R2.

Note added after the readout (29 December, before the whole-file comparison of R1): R2 gives 1.95% of samples with an equal fingerprint within the same series for text files (1,328/68,165), above the limit of 1%; as registered the class is removed before the readout (294 series remain). The readout over all file types is reported and does not enter the decision. Two diagnostics are added, report only: (a) in which series the equal fingerprints within a series of text files concentrate, and whether the Agilent slide barcodes are equal (to separate a fingerprint that does not discriminate from one file attached to two samples); (b) the same whole-file comparison on a further 60 twin sample pairs drawn from all file types with seed 20261230.
