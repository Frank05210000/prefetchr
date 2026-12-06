---
name: prefetchr
description: Use the locally installed R package prefetchr whenever writing or running R code on large DNA methylation (or any large numeric) matrices — beta/M-value matrices from 450K/EPIC arrays, limma lmFit/eBayes on hundreds of thousands of CpGs, permutation tests (with or without covariates), IDAT preprocessing with sesame/BMIQ, ComBat batch correction, bumphunter/DMR search, EpiDISH cell-type deconvolution, robust rlm EWAS, ComBat batch correction, bumphunter/DMR search, EpiDISH cell-type deconvolution, robust rlm EWAS, PCA or sample correlation of the samples, nested cross-validation with glmnet, or any data too big for RAM (16 GB Mac). Triggers on limma, lmFit, ComBat, sva, bumphunter, DMR, EpiDISH, rlm, ComBat, sva, bumphunter, DMR, EpiDISH, rlm, prcomp on methylation, permutation test, sesame, readIDATpair, BMIQ, glmnet CV, fread of a multi-GB matrix, swap or out-of-memory problems.
---

# prefetchr: fast out-of-core methylation analysis (installed locally)

`library(prefetchr)` is installed on this machine (Apple M4, 16 GB RAM, Metal GPU).
It keeps a matrix on SSD in a `.pfm` file and streams it in blocks, with a background
reader and several R workers; heavy statistics also run on the Metal GPU.
Check the installed version with `packageVersion("prefetchr")`; full reference:
`?prefetchr`.

## When to use it (and when not)

- Use it when the matrix is large (roughly > 1 GB, e.g. EPIC 850K x 100+ samples) or
  the same computation is repeated (permutations, CV grids), or the machine swaps.
- Do NOT bother for small data (27K arrays, a few thousand rows): base R / limma in
  memory is as fast or faster. `pf_pca`/`pf_cor` read the file twice, so for data that
  already fits in RAM `prcomp`/`cor` are faster.

## Instead of ... use ...

| Usual code | prefetchr | Measured on this machine |
|---|---|---|
| `fread` / `read.csv` a multi-GB matrix | `pfm_import_text(file, "x.pfm")` once, then `x <- pfm_open("x.pfm")` | memory stays at one block |
| `limma::lmFit(M, design)` | `fit <- pf_gpu_lmfit(x, design)` then `limma::eBayes(fit)` (GPU, up to 16 coefficients); `pf_lmfit(x, design)` on CPU | 326K x 314, 11 coef: 0.6 s vs 10.5 s, identical FDR set |
| permutation loop of a two-group t-test | `pf_gpu_permtest(x, group, B = 1000)` (`pf_permtest` = CPU) | 0.4 s vs 15.9 s |
| permutation test adjusting for covariates (age, sex, cell types, smoking) | `pf_permtest_lm(x, design, coef = "groupcase", B = 1000)` (Freedman-Lane) | B=1000: GPU 1.2 s vs CPU 115 s |
| row-wise Welch t / means | `pf_rowstats(x, group)` | |
| any row-wise function `f(m)` | `pf_apply(x, f, combine = rbind)`; write a transformed matrix with `pf_map(x, f, "out.pfm")` | |
| `prcomp(t(M))`, `cor(M)`, `rowVars` | `pf_pca(x, k = 10, top = 20000, transform = "M")`, `pf_cor(x)`, `pf_rowvars(x)` | only for data that does not fit in RAM |
| sesame `readIDATpair` / `prepSesame` / BMIQ loop | `pf_preprocess_idat(prefixes, "betas.pfm", platform = "EPIC")` | 88 samples: 5.4 min vs 39.2 min; picks worker count from measured memory |
| sklearn/glmnet nested CV loop | `pf_nested_cv(M, y, groups, covariates, mode = "methyl")` | ~6x faster than the Python version |
| `sva::ComBat(M, batch, mod)` | `pf_combat(x, batch, mod, path = "combat.pfm")` (parametric EB; writes a new .pfm) | 200K x 100: 5.6 s vs 30.1 s, 0.8 vs 2.8 GB |
| `bumphunter::bumphunter` / minfi DMR search | `pf_dmr(x, design, coef, chr, pos, B = 100)` (same regions and p values) | 200K x 100, B=100: 8.3 s vs 65.1 s |
| `EpiDISH::epidish` (blood cell fractions) | `pf_celltype(x, ref = "blood", method = "RPC")` | 450K x 200: same time, 175 MB vs 2.4 GB |
| per-CpG `MASS::rlm` loop (robust EWAS) | `pf_rlm(x, design, coef = 2, psi = "huber")` | 300K x 300: 17 s vs ~446 s |

## Key details

- Input is a `.pfm` path or `pfm_open()` object; rows = probes, columns = samples.
  Create one with `pfm_write(matrix, path)`, `pfm_writer()` (incremental),
  `pfm_import_text()` or `pf_preprocess_idat()`.
- GPU functions take beta values and convert to M-values themselves
  (`transform = "M"`, default); pass `transform = "none"` if the file already holds M-values.
- `dtype = "uint16"` halves the file (10.4 GB -> 5.2 GB, GPU limma 1.9 s vs ~5 s) at a
  precision of 1.5e-5 in beta; use `float32` (default) when results must match exactly.
- Permutation p values have a floor of 1/(B+1): with ~10^5 tests, B = 1000 cannot reach
  FDR significance; use limma p values for FDR and permutations to confirm hits, or raise B.
- Parallelism and block size are chosen automatically by `pf_plan()` from SSD speed and
  free memory; do not hand-tune unless asked. `pf_last_stats()` reports the last run.
- If prefetchr is missing, install from `R-Stream/prefetchr_<version>.tar.gz` in the
  user's project or the private GitHub repo `Frank05210000/prefetchr`.
