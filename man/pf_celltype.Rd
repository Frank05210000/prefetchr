\name{pf_celltype}
\alias{pf_celltype}
\title{Reference-based cell-type deconvolution (EpiDISH) for a .pfm file}
\description{
Estimates cell-type fractions for every sample of a beta-value \code{.pfm} file
with the EpiDISH methods (RPC, CBS, CP), without loading the file. Only the rows
whose names are in the reference are read, in one streaming pass over the
chunks that contain them; the per-sample fits then run in parallel in forked
workers on the small reference-CpG matrix. Results equal
\code{EpiDISH::epidish(beta.m, ref.m, method)} on the in-memory matrix.
}
\usage{
pf_celltype(x, ref = "blood", method = c("RPC", "CBS", "CP"),
            constraint = c("inequality", "equality"), maxit = 50,
            plan = NULL, verbose = FALSE, nu.v = c(0.25, 0.5, 0.75))
}
\arguments{
  \item{x}{a \code{pfm} object or path of a \code{.pfm} file with CpG row names
    (rows = CpGs, columns = samples, beta values).}
  \item{ref}{\code{"blood"} (EpiDISH \code{centDHSbloodDMC.m}, 7 blood cell
    types), \code{"blood12"} (EpiDISH \code{cent12CT.m}, 12 types), or a numeric
    matrix with CpG row names and cell-type column names.}
  \item{method}{\code{"RPC"} robust partial correlations (\code{MASS::rlm}),
    \code{"CBS"} support vector regression (needs \pkg{e1071}), or \code{"CP"}
    Houseman constrained projection (\pkg{quadprog}).}
  \item{constraint}{for CP: \code{"inequality"} (fractions sum to at most 1) or
    \code{"equality"} (sum to 1).}
  \item{maxit}{maximum IRLS iterations for \code{rlm} (RPC).}
  \item{plan}{optional list; \code{workers} sets the number of forked workers
    for both reading and fitting (default: all cores, capped by free RAM at
    about 150 MB per worker); \code{chunk_rows}, \code{depth},
    \code{io_threads}, \code{nocache} tune the read.}
  \item{verbose}{print counts and read / fit timing.}
  \item{nu.v}{nu values tried by CBS (as in \code{epidish}).}
}
\value{
A list: \code{estF} (samples x cell types), \code{ref} (reference rows used),
\code{dataREF} (the extracted reference-CpG beta matrix), \code{n_cpg_used},
\code{missing_cpg} (reference CpGs not in the file); for RPC also
\code{converged} (per sample), for CBS \code{nu} (chosen per sample).
}
\details{
NA values are dropped per sample (the rest of that sample's reference CpGs are
used), which is what \code{rlm}'s default \code{na.omit} does in EpiDISH; EpiDISH's
CP and CBS stop on NA instead. A file without row names cannot be matched to the
reference. Row extraction uses the same chunked read as \code{pfm_read(x, rows)}.
}
\seealso{\code{\link{pfm_read}}, \code{EpiDISH::epidish}}
\examples{
\dontrun{
f <- pfm_open("beta.pfm")
cf <- pf_celltype(f, "blood", "RPC", verbose = TRUE)
head(cf$estF)
}
}
