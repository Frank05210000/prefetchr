\name{prefetchr}
\alias{prefetchr}
\alias{pfm_open}
\alias{pfm_write}
\alias{pfm_writer}
\alias{pfm_read}
\alias{pfm_import_text}
\alias{pf_stream}
\alias{pf_next}
\alias{pf_close}
\alias{pf_stream_stats}
\alias{pf_apply}
\alias{pf_map}
\alias{pf_plan}
\alias{pf_last_stats}
\alias{pf_sysinfo}
\alias{pf_rowstats}
\alias{pf_lmfit}
\alias{pf_gpu_info}
\alias{pf_gpu_lmfit}
\alias{pf_gpu_permtest}
\alias{pf_permtest}
\alias{pf_preprocess_idat}
\alias{pf_nested_cv}
\alias{pf_permtest_lm}
\alias{pf_pca}
\alias{pf_cor}
\alias{pf_rowvars}
\alias{print.pf_pca}
\alias{dim.pfm}
\alias{dimnames.pfm}
\alias{print.pfm}
\alias{print.pf_plan}
\title{Out-of-core block streaming with prefetch for large matrices}
\description{
Large numeric matrices (for example DNA methylation beta values) are kept on
SSD in a row-block file (\code{.pfm}). \code{pf_apply} streams row chunks
through an R function: a C++ background thread reads the next chunks while R
computes on the current one, so memory holds only the chunks in use. Several R
workers stream in parallel. \code{pf_plan} measures SSD throughput, per-chunk
compute time, parallel efficiency and temporary memory of the function, and
chooses chunk size, worker count, prefetch depth and page-cache policy.
}
\usage{
pfm_open(path)
pfm_write(x, path, block_rows = NULL, dtype = c("float32", "float64", "uint16"), range = c(0, 1))
pfm_writer(path, ncol, block_rows = NULL, dtype = c("float32", "float64", "uint16"),
           colnames = NULL, range = c(0, 1))
pfm_read(x, rows = NULL)
pfm_import_text(file, path, sep = ",", header = TRUE, chunk_lines = 50000L,
                block_rows = NULL, dtype = c("float32", "float64", "uint16"), range = c(0, 1))
pf_stream(x, chunk_rows = NULL, depth = 2L, io_threads = 1L, nocache = FALSE,
          chunks = NULL)
pf_next(s, dimnames = TRUE)
pf_close(s)
pf_stream_stats(s)
pf_apply(x, FUN, ..., plan = NULL, combine = NULL, chunks = NULL, verbose = FALSE)
pf_map(x, FUN, path, ..., dtype = c("float32", "float64", "uint16"), range = c(0, 1),
       plan = NULL, verbose = FALSE)
pf_plan(x, FUN = NULL, ..., mem_fraction = 0.5, max_workers = NULL,
        pilot_mb = 32, target_mb = 32, verbose = TRUE)
pf_last_stats()
pf_sysinfo()
pf_rowstats(x, group, plan = NULL, verbose = FALSE)
pf_lmfit(x, design, transform = NULL, plan = NULL, verbose = FALSE, ...)
pf_gpu_info()
pf_gpu_lmfit(x, design, transform = c("M", "none"), clamp = 1e-3,
             chunk_mb = 128, depth = 3L, nocache = NULL, verbose = FALSE)
pf_gpu_permtest(x, group, B = 1000L, transform = c("M", "none"), clamp = 1e-3,
                seed = 1L, tol = 1e-5, chunk_mb = 64, depth = 3L, nocache = NULL,
                verbose = FALSE)
pf_permtest(x, group, B = 1000L, transform = c("M", "none"), clamp = 1e-3,
            seed = 1L, tol = 1e-5, plan = NULL, verbose = FALSE)
pf_preprocess_idat(prefixes, path, platform = c("EPIC", "HM450"),
                   sample_names = NULL, steps = "QCDPB", bmiq = TRUE, seed = 1L,
                   workers = NULL, mem_fraction = 0.5, tmp = paste0(path, ".parts"),
                   dtype = c("float32", "float64", "uint16"), keep_parts = FALSE, verbose = TRUE)
pf_nested_cv(x, y, groups = NULL, covariates = NULL, K = c(20, 100, 500, 2000),
             C = c(0.05, 0.5), alpha = 0.5, mode = c("methyl", "resid", "methyl+cov"),
             outer = 5L, inner = 3L, repeats = 5L, seed = 42L, workers = NULL,
             mem_fraction = 0.5, final = TRUE, verbose = TRUE)
pf_permtest_lm(x, design, coef = 2L, B = 1000L, transform = c("M", "none"),
               clamp = 1e-4, seed = 1L, tol = 1e-5, gpu = NULL, chunk_mb = 128,
               depth = 3L, nocache = NULL, plan = NULL, verbose = FALSE)
pf_pca(x, k = 10L, top = NULL, rows = NULL, transform = NULL, clamp = 1e-4,
       scale = FALSE, rotation = FALSE, plan = NULL, verbose = FALSE)
pf_cor(x, transform = NULL, clamp = 1e-4, rows = NULL, cov = FALSE, plan = NULL)
pf_rowvars(x, transform = NULL, clamp = 1e-4, plan = NULL)
\method{print}{pf_pca}(x, ...)
\method{dim}{pfm}(x)
\method{dimnames}{pfm}(x)
\method{print}{pfm}(x, ...)
\method{print}{pf_plan}(x, ...)
}
\arguments{
  \item{x}{a \code{pfm} object from \code{pfm_open} or a path to a \code{.pfm}
    file; for \code{pfm_write} an in-memory matrix; for print methods the object.}
  \item{path}{file path of a \code{.pfm} file.}
  \item{file}{delimited text file (may be \code{.gz}); first column = row names.}
  \item{block_rows}{rows per file block; default gives about 4 MB blocks.}
  \item{dtype}{storage type on disk: \code{"float32"} (half the size, about 7
    significant digits), \code{"float64"} (exact) or \code{"uint16"} (a quarter of the
    size: fixed point over \code{range}, 65,535 steps; for beta values in [0, 1] the
    rounding error is at most 7.6e-6; values outside \code{range} are clipped with a warning).}
  \item{range}{value range of \code{"uint16"} storage.}
  \item{ncol, colnames}{number and names of columns for \code{pfm_writer}.}
  \item{rows}{row indices to read; \code{NULL} reads all rows.}
  \item{sep, header, chunk_lines}{text parsing options for \code{pfm_import_text}.}
  \item{chunk_rows}{rows per chunk (rounded to a multiple of \code{block_rows}).}
  \item{depth}{prefetch depth (number of chunks read ahead); \code{0} = no
    prefetch, the R thread reads each chunk itself.}
  \item{io_threads}{background reader threads per stream.}
  \item{nocache}{bypass the operating-system page cache (macOS \code{F_NOCACHE}).}
  \item{chunks}{1-based chunk indices in the order they are read (the read plan).}
  \item{s}{a stream from \code{pf_stream}.}
  \item{dimnames}{attach row and column names to each chunk.}
  \item{FUN}{function of a chunk (double matrix with attribute
    \code{row_start}) and \code{...}.}
  \item{...}{further arguments to \code{FUN} (or to \code{limma::lmFit} for
    \code{pf_lmfit}); for print methods ignored.}
  \item{plan}{\code{NULL} for automatic planning, or a \code{pf_plan} / list with
    \code{chunk_rows}, \code{workers}, \code{depth}, \code{io_threads}, \code{nocache}.}
  \item{combine}{function combining per-chunk results; default \code{c} for
    vectors and \code{rbind} for matrices or data frames.}
  \item{verbose}{print the plan and a timing breakdown.}
  \item{mem_fraction}{share of currently available RAM the plan may use.}
  \item{max_workers}{upper limit on workers (default: all logical cores).}
  \item{pilot_mb, target_mb}{size of the pilot chunk and of the target chunk, in MB.}
  \item{group}{two-level factor of length \code{ncol(x)}; second level vs first.}
  \item{design}{design matrix for \code{limma::lmFit}.}
  \item{transform}{for \code{pf_lmfit}: optional function applied to each chunk
    before fitting (for example beta to M values). For the GPU functions and
    \code{pf_permtest}: \code{"M"} (beta to M value) or \code{"none"}.}
  \item{clamp}{beta values are clamped to [clamp, 1 - clamp] before the M transform.}
  \item{chunk_mb}{GPU chunk size in MB of float32 data.}
  \item{B}{number of permutations.}
  \item{seed}{random seed for the permutations (CPU and GPU use the same ones).}
  \item{tol}{relative tolerance when counting permutation statistics >= the observed one.}
  \item{prefixes}{IDAT path prefixes (without \code{_Grn.idat} / \code{_Red.idat}), e.g. from
    \code{sesame::searchIDATprefixes}.}
  \item{platform}{array platform passed to \code{sesame::inferSex}.}
  \item{sample_names}{column names of the result (default: basename of the prefixes).}
  \item{steps}{\code{sesame::prepSesame} step code.}
  \item{bmiq}{apply \code{wateRmelon::BMIQ} type-II correction after SeSAMe.}
  \item{workers}{number of parallel workers; \code{NULL} chooses from measured memory per
    sample (IDAT) or per task (CV) and \code{mem_fraction} of the available RAM.}
  \item{tmp}{folder for per-sample parts; reruns skip samples already done (resumable).}
  \item{keep_parts}{keep the per-sample parts after assembling.}
  \item{y}{binary outcome per sample (0/1, logical or two-level factor; second level = 1).}
  \item{groups}{grouping (e.g. chip or batch); a whole group is kept in one fold.}
  \item{covariates}{sample x covariate matrix (e.g. cell proportions, sex) for
    \code{mode = "resid"} (regressed out of every site inside the training fold) or
    \code{"methyl+cov"} (added as features).}
  \item{K}{numbers of top sites (by training-fold Welch |t|) to try; \code{NULL} uses all.}
  \item{C}{inverse regularisation strengths as in scikit-learn (lambda = 1 / (C n)).}
  \item{alpha}{elastic-net mixing (scikit-learn \code{l1_ratio}).}
  \item{mode}{features: sites only, sites after covariate residualisation, or sites plus covariates.}
  \item{outer, inner, repeats}{outer folds, inner folds for choosing K and C, and repeats of the outer split.}
  \item{final}{choose K and C on all samples and return the selected sites.}
  \item{coef}{column (name or index) of \code{design} to test; the other columns are
    covariates and must include an intercept.}
  \item{gpu}{use the Metal GPU (default when the file is float32 or uint16 and a GPU exists).}
  \item{k}{number of principal components returned.}
  \item{top}{use only the \code{top} most variable rows (after \code{transform}).}
  \item{scale}{scale every row to unit variance before the PCA.}
  \item{rotation}{also return the row loadings (second pass over the file).}
  \item{cov}{return the covariance instead of the correlation.}
}
\value{
\code{pf_apply}: the combined results of \code{FUN} in row order.
\code{pf_map} / \code{pfm_write} / \code{pfm_import_text} / writer \code{close()}:
a \code{pfm} object. \code{pf_plan}: a \code{pf_plan} list. \code{pf_rowstats}:
a data frame with group sizes, means, variances, delta, Welch t, df and p.
\code{pf_lmfit}, \code{pf_gpu_lmfit}: an \code{MArrayLM} object for
\code{limma::eBayes}. \code{pf_preprocess_idat}: a \code{pfm} object with attribute \code{qc}.
\code{pf_nested_cv}: a list (see Methylation helpers).
\code{pf_permtest_lm}: a data frame with t, count and p (attribute \code{df}).
\code{pf_pca}: a list with \code{sdev}, scores \code{x}, \code{var_explained},
\code{n_rows} and optionally \code{rotation}. \code{pf_cor}: an n x n matrix.
\code{pf_gpu_permtest}, \code{pf_permtest}: a data frame
with the observed Welch t, the number of permutations at least as extreme, and
the permutation p value (count + 1) / (B + 1).
}
\section{Whole-matrix and covariate-adjusted computations}{
\code{pf_pca} accumulates the n x n Gram matrix of the row-centred data over row chunks
(rows with missing values are skipped), so it equals \code{prcomp(t(X), center = TRUE)} on
the same rows without holding X in memory. \code{top} adds a first pass that ranks rows by
variance. \code{pf_cor} accumulates sample cross-products and sums in one pass.

\code{pf_permtest_lm} is a Freedman-Lane permutation test: the residuals of the covariate-only
model are permuted, added back to its fitted values, and the full model is refitted; the
statistic is the ordinary least-squares t of \code{coef}. All permutations are computed
with one matrix product per chunk (centred rows times a precomputed n x (B+1)(q+1)+q
projection matrix), on the GPU or with BLAS.
}
\section{Methylation helpers}{
\code{pf_preprocess_idat} runs the SeSAMe pipeline (\code{readIDATpair}, \code{pOOBAH} for
the detection-failure rate, \code{prepSesame}, \code{inferSex}, optional BMIQ) on every sample
and writes a \code{.pfm} file plus \code{<path>.sampleqc.csv}. It processes one sample first
to measure how much memory a sample needs, then runs only as many workers as fit in
\code{mem_fraction} of the available RAM. BMIQ fits on a random subset of probes, so
\code{seed} (\code{seed + i} for sample i) makes the output reproducible.

\code{pf_nested_cv} is a nested, grouped, stratified cross-validation of an elastic-net
logistic regression (\code{glmnet}) with top-K Welch-t site selection inside each training
fold. Imputation (training median), residualisation and the site ranking are computed once
per split and reused for every K; every C of one K is one glmnet path; the outer
folds x repeats run in parallel. Returns the AUC per repeat, out-of-fold probabilities,
the chosen K/C counts and (if \code{final}) the final K, C and sites.
}
\details{
The GPU functions (Apple Metal, macOS) read float32 files straight from SSD into
shared GPU memory (no double conversion, no copy) while the GPU works on the
previous chunk. Arithmetic is float32 with Kahan summation; rows with missing
values are refitted on the CPU by limma (\code{pf_gpu_lmfit}) or returned as
\code{NA} (\code{pf_gpu_permtest}).
}
\examples{
x <- matrix(runif(2e5), 20000, 10)
f <- pfm_write(x, tempfile(fileext = ".pfm"), dtype = "float64")
r <- pf_apply(f, rowMeans, plan = list(chunk_rows = 4096, workers = 1L))
all.equal(unname(r), rowMeans(x))
}
