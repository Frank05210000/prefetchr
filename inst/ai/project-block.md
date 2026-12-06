## Large-matrix R work: use prefetchr

This machine has the R package **prefetchr** installed (SSD block streaming, multi-core and
Metal GPU). For large methylation or numeric matrices (> ~1 GB, or repeated work such as
permutations and CV grids) prefer it over loading everything into memory:

- `limma::lmFit` -> `pf_gpu_lmfit(x, design)` then `limma::eBayes()` (CPU: `pf_lmfit`)
- permutation tests -> `pf_gpu_permtest(x, group, B)`; with covariates -> `pf_permtest_lm(x, design, coef, B)`
- IDAT + sesame + BMIQ -> `pf_preprocess_idat(prefixes, "betas.pfm")`
- PCA / sample correlation of data larger than RAM -> `pf_pca()`, `pf_cor()`
- nested CV with glmnet -> `pf_nested_cv()`
- `sva::ComBat` -> `pf_combat()`; `bumphunter` DMRs -> `pf_dmr()`; `EpiDISH::epidish` -> `pf_celltype()`; per-CpG `MASS::rlm` -> `pf_rlm()`
- any row-wise function -> `pf_apply(x, f)`; big text matrix -> `pfm_import_text()` once

Not worth it for small data (27K arrays, a few thousand rows). Details: `?prefetchr`.
