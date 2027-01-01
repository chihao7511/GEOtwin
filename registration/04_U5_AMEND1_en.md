# U5, amendment 1

English rendering of `PREREG_U5_AMEND1.md`. Written late on 22 December 2026, before any expression matrix was read or any model run.

Reason: almost all papers read for A2 use univariable screening (differential expression or univariable Cox) followed by LASSO. The registered "LASSO directly" often selects an empty model under noise labels and does not measure what the literature does.

- The main definition becomes: the 5,000 common probes with the largest variance in A → univariable P < 0.05 within A (t test for classification, univariable Cox score test for survival) → glmnet L1 with `lambda.min` chosen by 5-fold cross-validation within A. In the de-duplicated version every fold repeats the whole procedure from screening.
- The originally registered definition without screening is kept as report only (40 directed pairs drawn for U5a).
- An empty model is recorded as AUC 0.5 and not significant. Scores are the linear predictor without intercept. The numerical criteria are unchanged.
