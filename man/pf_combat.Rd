\name{pf_combat}
\alias{pf_combat}
\title{ComBat batch correction streamed from a .pfm file}
\description{
Empirical-Bayes batch correction identical to \code{sva::ComBat} (parametric prior),
computed out of core: the matrix is never loaded. Pass 1 streams row chunks and
keeps only per-row statistics (OLS coefficients on \code{cbind(batch design, mod)},
pooled variance, and per batch the number of observed values, mean and variance of
the standardised data). The hyperpriors (\code{gamma.bar}, \code{t2}, \code{a.prior},
\code{b.prior}) and the \code{it.sol} iterations are then computed in memory,
vectorised over rows; \code{it.sol}'s sum of squares is obtained exactly as
\eqn{SS + n(\bar s - \gamma)^2}{SS + n (mean - gamma)^2}, so no extra pass is needed.
Pass 2 writes the adjusted matrix to \code{path} with \code{\link{pf_map}}.
}
\usage{
pf_combat(x, batch, mod = NULL, path, par.prior = TRUE, mean.only = FALSE,
          ref.batch = NULL, transform = c("none", "M"), clamp = 1e-4,
          dtype = "float32", plan = NULL, verbose = FALSE)
}
\arguments{
\item{x}{a \code{pfm} object or path to a .pfm file (rows = features/CpGs, columns = samples).}
\item{batch}{batch of each sample (length \code{ncol(x)}).}
\item{mod}{optional model matrix of covariates to preserve (as in \code{sva::ComBat}),
  e.g. \code{model.matrix(~ group)}; an intercept column is dropped automatically.}
\item{path}{output .pfm file.}
\item{par.prior}{must be \code{TRUE}: the non-parametric prior compares every row with
  every other row and is not implemented.}
\item{mean.only}{adjust only the mean (forced to \code{TRUE} if a batch has one sample).}
\item{ref.batch}{optional reference batch, which is left unchanged; the others are
  adjusted towards it.}
\item{transform}{\code{"M"}: beta values are clamped to \code{[clamp, 1 - clamp]},
  converted to M values (\eqn{log2(b/(1-b))}) and ComBat runs on M values; the result
  is converted back to beta (\eqn{2^M/(1+2^M)}) before writing. Unadjusted rows and the
  reference batch are written back as the original, unclamped input values.}
\item{clamp}{clamp used by \code{transform = "M"}.}
\item{dtype}{storage type of the output: \code{"float32"}, \code{"float64"} or
  \code{"uint16"} (only for values in [0, 1]).}
\item{plan}{\code{NULL} (automatic, see \code{\link{pf_plan}}) or a list with
  \code{chunk_rows}, \code{workers}, ...; used for both passes.}
\item{verbose}{print streaming statistics and notes.}
}
\details{
Missing values and special rows follow \code{sva::ComBat}:
\itemize{
\item Rows with \code{NA}s are fitted on their observed values (sva's \code{Beta.NA}).
  As in sva, if any \code{NA} is present among the adjusted rows the pooled variance of
  \emph{all} rows is computed with \code{rowVars} (denominator n - 1, centred residuals)
  instead of the mean squared residual. \code{NA}s stay \code{NA} in the output.
\item Rows that are constant within a batch (of more than one sample) are not adjusted
  and do not enter the priors; they are written unchanged.
\item Difference from sva: rows that cannot be estimated (e.g. fewer than two observed
  values in a batch, or all values missing in a batch) would make sva return \code{NA}
  for the whole matrix; here they are excluded from the priors and written unchanged
  (counted in \code{n.skipped}). The \code{it.sol} convergence criterion ignores
  \code{NaN} ratios (\code{max(..., na.rm = TRUE)}).
}
Memory: about \eqn{8 (p + 4 + 9 k)}{8 (p + 4 + 9k)} bytes per row (\eqn{p} design
columns, \eqn{k} batches) plus one chunk per worker, independent of the number of samples.
}
\value{
The output \code{pfm} (as \code{\link{pfm_open}(path)}), with attribute \code{"combat"}:
a list with \code{gamma.bar}, \code{t2}, \code{a.prior}, \code{b.prior}, \code{iterations}
(per batch), quantiles of \code{gamma.star} and \code{delta.star} per batch,
\code{n.adjusted}, \code{n.zero.var}, \code{n.skipped}, \code{missing.values},
\code{mean.only}, \code{ref.batch} and \code{transform}.
}
\references{
Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray expression
data using empirical Bayes methods. Biostatistics 8, 118-127.
}
\seealso{\code{\link{pf_map}}, \code{\link{pf_lmfit}}}
\examples{
\dontrun{
grp <- factor(pheno$group)
out <- pf_combat("beta.pfm", batch = pheno$slide, mod = model.matrix(~ grp),
                 path = "beta_combat.pfm", transform = "M")
attr(out, "combat")$gamma.star
}
}
