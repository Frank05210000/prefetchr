\name{pf_dmr}
\alias{pf_dmr}
\title{Differentially methylated regions (bumphunter), streamed from SSD}
\description{
  The bump hunting algorithm of \code{bumphunter::bumphunter} (Jaffe et al. 2012,
  used by minfi), computed on a \code{.pfm} file. The coefficient of \code{coef}
  is estimated for every CpG under the observed design and under \code{B} null
  designs (permutations of the \code{coef} column, or bootstraps of scaled
  residuals). Every one of these coefficients is linear in the data row, so all
  \code{B + 1} of them come from one streamed pass: one BLAS product
  \code{M \%*\% H} per chunk, where \code{H} (\code{n x (B + 1)}) stacks the hat
  row of each design. CpGs closer than \code{maxGap} form clusters
  (\code{clusterMaker}); candidate regions are runs with
  \eqn{|\beta| \ge} \code{cutoff} (\code{regionFinder}); region p values and FWER
  compare each region's length and mean coefficient (and area) with the regions
  of the \code{B} null coefficient vectors, which are found for all \code{B}
  columns at once by vectorised run-length segmentation.
}
\usage{
pf_dmr(x, design, coef = 2L, chr, pos, cutoff = NULL, pickCutoffQ = 0.99, maxGap = 500,
       smooth = FALSE, B = 100, nullMethod = c("permutation", "bootstrap"),
       transform = c("M", "none"), seed = 1L, gpu = NULL, plan = NULL, verbose = FALSE,
       permutations = NULL, clamp = 1e-4, smoothFunction = NULL, ...)
}
\arguments{
  \item{x}{a \code{pfm} object or path (rows = CpGs, columns = samples), or an in-memory matrix.}
  \item{design}{design matrix with \code{ncol(x)} rows.}
  \item{coef}{column of \code{design} (index or name) to test.}
  \item{chr, pos}{chromosome and position of each row.}
  \item{cutoff}{threshold on the (smoothed) coefficient, length 1 (symmetric) or 2.
    \code{NULL} picks the \code{pickCutoffQ} quantile of the absolute null
    coefficients, like \code{bumphunter(pickCutoff = TRUE)}.}
  \item{pickCutoffQ}{quantile used when \code{cutoff = NULL}.}
  \item{maxGap}{maximum gap (bp) between CpGs of one cluster.}
  \item{smooth}{smooth coefficients within clusters with \code{bumphunter::smoother}
    (needs bumphunter; default smoother \code{locfitByCluster}).}
  \item{B}{number of permutations / bootstraps.}
  \item{nullMethod}{\code{"permutation"} (permute the \code{coef} column) or \code{"bootstrap"}.}
  \item{transform}{\code{"M"} turns beta values into M values (\code{log2(b / (1 - b))},
    clamped to \code{[clamp, 1 - clamp]}); \code{"none"} uses the stored values.}
  \item{seed}{seed for the permutations: \code{set.seed(seed); replicate(B, sample.int(n))},
    the same draws as \code{set.seed(seed); bumphunter(...)} (without smoothing).}
  \item{gpu}{accepted for interface symmetry; the computation uses CPU BLAS (the Metal
    OLS kernel supports at most 16 columns).}
  \item{plan}{streaming plan for \code{\link{pf_apply}} (\code{NULL} = automatic).}
  \item{verbose}{print progress and streaming statistics.}
  \item{permutations}{optional \code{n x B} matrix of permutation (or bootstrap) indices;
    overrides \code{B} and \code{seed}.}
  \item{clamp}{clamp used by \code{transform = "M"}.}
  \item{smoothFunction, ...}{smoother and its arguments when \code{smooth = TRUE}.}
}
\value{
  A list of class \code{"bumps"} like bumphunter's: \code{table} (one row per region:
  chr, start, end, value, area, cluster, indexStart, indexEnd, L, clusterL, p.value,
  fwer, p.valueArea, fwerArea, ordered by fwer then -area), \code{coef} (raw
  coefficients), \code{fitted} (smoothed or raw), \code{pvaluesMarginal},
  \code{null$nregions} (regions per null set) and \code{algorithm} (settings,
  permutations used and timings).
}
\details{
  With the same permutations the regions table and p values equal
  \code{bumphunter::bumphunter} (checked in \code{tests/test-dmr.R}). Note that
  \code{bumphunter}'s matrix method ignores a \code{permutations} argument; with
  \code{smooth = TRUE} it draws its permutations after smoothing, so the seeds do not
  correspond and \code{permutations} must be given to reproduce it. Memory: the
  \code{nrow(x) x B} null coefficient matrix is kept in RAM (8 bytes per value).
  Without bumphunter installed, clustering and region finding use internal
  equivalents (smoothing requires bumphunter).
}
\examples{
\dontrun{
r <- pf_dmr("beta.pfm", model.matrix(~ group), chr = anno$chr, pos = anno$pos,
            cutoff = 0.2, B = 1000)
head(r$table)
}
}
