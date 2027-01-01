# Second batch, amendment 1

English rendering of `PREREG_PHASE2_AMEND1.md`. Written on 28 December 2026, after the gates of B4 were read.

The two gates of B4 have been read: whole-array comparison 60/60 identical (passed); scan-time conflicts 978/92,545 = 1.057% against a registered limit of ≤ 1%, **not passed**. As registered, the B4 gate is recorded as not passed, and the diagnostics below do not change that.

Three diagnostics are added, report only:

1. Origin of the conflicting pairs: by series pair, by file format and by size of the time difference, to see whether they concentrate in a few series.
2. Whole-array comparison of 60 pairs drawn at random from the 978 conflicting pairs with seed 20261228 (same array if at least 0.999 of all cells are equal after rounding to one decimal).
3. Conservative definition: every fingerprint group in which a scan-time conflict occurred is removed as a whole, and the archive-wide share of duplicated arrays, the number of twin series pairs and the paper-side incidence are recomputed and reported next to the unfiltered values. Where the text quotes archive-wide numbers it uses the conservative definition and states the gate readout.
