\name{pf_rlm}
\alias{pf_rlm}
\title{Per-row robust linear regression (M-estimation) streamed from SSD}
\description{
Fits, for every row (CpG) of a \code{.pfm} file, the robust regression
\code{MASS::rlm(y ~ design - 1, psi = psi.huber, method = "M", scale.est = "MAD")}
(or \code{psi.bisquare}) and returns one coefficient with the standard error of
\code{summary.rlm}, its t statistic and a p value. Iteratively reweighted least
squares is run for all rows of a chunk at once (matrix products instead of one
\code{rlm} call per row), and chunks run in parallel through \code{\link{pf_apply}}.
}
\usage{
pf_rlm(x, design, coef = 2L, psi = c("huber", "bisquare"), k = 1.345,
       maxit = 20, acc = 1e-4, transform = c("none", "M"), clamp = 1e-4,
       plan = NULL, verbose = FALSE)
}
\arguments{
\item{x}{a \code{pfm} object or path (rows = CpGs, columns = samples).}
\item{design}{numeric design matrix, one row per sample (column of \code{x}), full column rank;
  include an intercept column yourself (the model is fitted as \code{y ~ design - 1}).}
\item{coef}{index or column name of the coefficient to report.}
\item{psi}{\code{"huber"} (\code{MASS::psi.huber}) or \code{"bisquare"} (\code{MASS::psi.bisquare}).}
\item{k}{tuning constant: Huber's \code{k} (default 1.345). For \code{"bisquare"} it is the
  constant \code{c}; when \code{k} is not given, MASS's default \code{c = 4.685} is used.}
\item{maxit, acc}{as in \code{MASS::rlm}: at most \code{maxit} IRLS steps; a row has converged when
  \code{sqrt(sum((r_old - r_new)^2) / sum(r_old^2)) <= acc} (MASS's \code{test.vec = "resid"}).}
\item{transform}{\code{"M"} converts beta values to M values, \code{log2(b / (1 - b))}, after
  clamping to \code{[clamp, 1 - clamp]}.}
\item{clamp}{see \code{transform}.}
\item{plan}{\code{NULL} (measured by \code{\link{pf_plan}}) or a list with \code{chunk_rows}, \code{workers}, ...}
\item{verbose}{print the streaming timing report.}
}
\details{
The algorithm follows \code{MASS:::rlm.default} with \code{method = "M"},
\code{scale.est = "MAD"}, \code{init = "ls"}, no case weights: start from ordinary least squares;
each step sets the scale to \code{median(|r|) / 0.6745}, weights \code{w = psi(r/s)/(r/s)}, and solves
the weighted normal equations. For all rows at once the products \eqn{Q'WQ} (as
\eqn{Z'W}, with \eqn{Z} the \eqn{n \times p^2} matrix of products of columns of \eqn{Q}) and \eqn{Q'Wy}
are formed, where \eqn{Q} is an orthonormal basis of the design (for numerical stability), and the
\eqn{p \times p} systems are solved by a batched Cholesky decomposition written in vectorised R.
Rows that have converged are frozen, exactly as \code{rlm} stops, so the number of iterations and the
final scale agree with \code{rlm}.

Standard errors follow \code{MASS:::summary.rlm} (default \code{method = "XtX"}):
\code{S = sum((r w)^2) / (n - p)}, \code{kappa = 1 + p var(psi') / (n mean(psi')^2)},
\code{stddev = sqrt(S) kappa / mean(psi')}, \code{se = stddev sqrt(diag((X'X)^{-1}))}, where \code{r} are the
final residuals and \code{s} the scale of the last step. \code{t = estimate / se},
\code{p = 2 pt(-|t|, n - p)} (the p value is not part of \code{summary.rlm}; this is the usual EWAS choice).

Bisquare: with \code{method = "M"}, MASS starts bisquare from the least-squares fit (\code{init = "ls"},
the default) and uses the MAD scale; \code{pf_rlm} does the same, so it matches
\code{rlm(y ~ design - 1, psi = psi.bisquare)}. Because bisquare is redescending, a different start
(for example \code{init = "lts"}, or \code{method = "MM"}) can give a different local solution; those are
not implemented.

Rows with missing (or non-finite) values are fitted by \code{MASS::rlm} on their non-missing samples
(degrees of freedom \code{n_obs - p}); rows with too few observations or a rank-deficient design on the
remaining samples give \code{NA}.
}
\value{
A data frame with one row per row of \code{x}: \code{estimate}, \code{se}, \code{t}, \code{p},
\code{converged} (logical; \code{FALSE} where \code{rlm} would warn "failed to converge") and
\code{iterations}.
}
\note{
Uses \code{MASS} only for rows with missing values. Several BLAS threads per worker
can slow parallel runs down; a single-threaded BLAS is best with many workers.
}
\seealso{\code{\link{pf_apply}}, \code{\link{pf_lmfit}}, \code{MASS::rlm}}
\examples{
\dontrun{
d <- cbind(1, group = grp, age = age, cell = cell, sex = sex)
r <- pf_rlm("betas.pfm", d, coef = "group", transform = "M")
}
}
