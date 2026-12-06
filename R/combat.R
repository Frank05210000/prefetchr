# Out-of-core ComBat (Johnson, Li & Rabinovic 2007; sva::ComBat, parametric EB).
#
# Every quantity ComBat needs before the empirical-Bayes step is per row (per CpG):
# the OLS fit on cbind(batch design, mod), the pooled variance, and per batch the
# number of observed values, the mean and the variance of the standardised data.
# A chunk always holds whole rows, so pass 1 computes them chunk by chunk (in
# parallel) and keeps only an nrow x (p + 3 * nbatch + 4) table in memory. The
# hyperpriors (gamma.bar, t2, a.prior, b.prior) and the it.sol iterations are then
# computed in memory, vectorised over rows. it.sol needs sum((s - gamma)^2) over a
# batch at every iteration; this is SS + n * (mean - gamma)^2 with SS = (n - 1) * var,
# so no further pass over the data is needed. Pass 2 (pf_map) writes the adjusted
# matrix.

.combat_invlogit <- function(M) { e <- 2^M; e / (1 + e) }

#' Batch correction with ComBat, streamed from a .pfm file (sva::ComBat, out of core).
#'
#' See man/pf_combat.Rd for details.
pf_combat <- function(x, batch, mod = NULL, path, par.prior = TRUE, mean.only = FALSE,
                      ref.batch = NULL, transform = c("none", "M"), clamp = 1e-4,
                      dtype = "float32", plan = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  transform <- match.arg(transform)
  if (!par.prior) stop("pf_combat: only the parametric prior (par.prior = TRUE) is implemented; ",
                       "the non-parametric prior needs all rows x all rows and is not streamable")
  if (length(dim(batch)) > 1) stop("only one batch variable is allowed")
  batch <- as.factor(batch)
  N <- x$ncol
  if (length(batch) != N) stop("batch must have length ncol(x)")
  tf <- if (transform == "M") .as_transform("M", clamp) else identity
  itf <- if (transform == "M") .combat_invlogit else identity

  # ---- design, exactly as sva::ComBat builds it ----
  nb <- nlevels(batch)
  batches <- lapply(levels(batch), function(l) which(batch == l))
  n.batches <- lengths(batches)
  if (any(n.batches == 1)) {
    mean.only <- TRUE
    if (verbose) message("one batch has only one sample, setting mean.only = TRUE")
  }
  batchmod <- stats::model.matrix(~ -1 + batch)
  ref <- NULL
  if (!is.null(ref.batch)) {
    if (!(ref.batch %in% levels(batch))) stop("reference level ref.batch is not one of the levels of the batch variable")
    ref <- which(levels(batch) == ref.batch)
    batchmod[, ref] <- 1
  }
  design <- cbind(batchmod, mod)
  check <- apply(design, 2, function(z) all(z == 1))
  if (!is.null(ref)) check[ref] <- FALSE
  design <- as.matrix(design[, !check, drop = FALSE])
  storage.mode(design) <- "double"
  if (qr(design)$rank < ncol(design)) {
    if (ncol(design) == nb + 1) stop("The covariate is confounded with batch! Remove the covariate and rerun ComBat")
    stop("The covariates are confounded (with each other or with batch); remove confounded covariates")
  }
  P <- ncol(design)
  XtX <- crossprod(design)
  tmp <- design; tmp[, seq_len(nb)] <- 0                 # covariate part of the design
  batch.design <- design[, seq_len(nb), drop = FALSE]
  refcols <- if (is.null(ref)) seq_len(N) else batches[[ref]]
  gm_w <- if (is.null(ref)) n.batches / N else replace(numeric(nb), ref, 1)

  # stand.mean = grand mean (+ covariate effects), rows x samples
  stand_mean <- function(B) {
    gm <- drop(B[, seq_len(nb), drop = FALSE] %*% gm_w)
    gm + tcrossprod(B, tmp)
  }

  # ---- pass 1: per-row fit and per-batch moments ----
  pass1 <- function(m) {
    m <- tf(m)
    n <- nrow(m)
    na <- is.na(m)
    nNA <- rowSums(na)
    B <- matrix(NA_real_, n, P)
    cc <- nNA == 0
    if (any(cc)) B[cc, ] <- t(solve(XtX, crossprod(design, t(m[cc, , drop = FALSE]))))
    for (r in which(!cc)) {                             # sva's Beta.NA: OLS on observed values
      ok <- !na[r, ]
      if (!any(ok)) next
      Xo <- design[ok, , drop = FALSE]
      B[r, ] <- tryCatch(solve(crossprod(Xo), crossprod(Xo, m[r, ok])), error = function(e) NA_real_)
    }
    resid <- m - tcrossprod(B, design)
    rr <- resid[, refcols, drop = FALSE]
    vpA <- rowMeans(rr^2)                               # sva, no missing values anywhere
    vpB <- matrixStats::rowVars(rr, na.rm = TRUE)       # sva, some missing value somewhere
    u <- m - stand_mean(B)                              # = s.data * sqrt(var.pooled)
    zero <- logical(n)
    nobs <- mu <- vu <- matrix(NA_real_, n, nb)
    for (i in seq_len(nb)) {
      b <- batches[[i]]
      if (length(b) > 1) {
        mb <- m[, b, drop = FALSE]
        z <- matrixStats::rowMins(mb) == matrixStats::rowMaxs(mb)   # uniform within batch
        zero <- zero | (!is.na(z) & z)
      }
      ub <- u[, b, drop = FALSE]
      nobs[, i] <- length(b) - rowSums(na[, b, drop = FALSE])
      mu[, i] <- matrixStats::rowMeans2(ub, na.rm = TRUE)
      vu[, i] <- if (length(b) > 1) matrixStats::rowVars(ub, na.rm = TRUE) else NA_real_
    }
    cbind(B, vpA, vpB, nNA, zero, nobs, mu, vu)
  }
  S <- pf_apply(x, pass1, plan = plan, combine = rbind, verbose = verbose)
  S <- unname(S)
  iB <- seq_len(P); c0 <- P
  vpA <- S[, c0 + 1]; vpB <- S[, c0 + 2]; nNA <- S[, c0 + 3]; zero <- S[, c0 + 4] > 0
  ib <- function(k) c0 + 4 + (k - 1) * nb + seq_len(nb)
  nobs <- S[, ib(1), drop = FALSE]; mu <- S[, ib(2), drop = FALSE]; vu <- S[, ib(3), drop = FALSE]
  Bhat <- S[, iB, drop = FALSE]
  rm(S)

  keep <- !zero
  NAs <- any(nNA[keep] > 0)
  vp <- if (NAs) vpB else vpA
  sd <- sqrt(vp)
  mbar <- mu / sd                                       # per-batch mean of s.data
  gamma.hat <- mbar
  if (!is.null(ref)) gamma.hat[, -ref] <- mbar[, -ref, drop = FALSE] - mbar[, ref]
  delta.hat <- if (mean.only) matrix(1, nrow(mbar), nb) else vu / vp
  SS <- vu * (nobs - 1) / vp                            # sum of squares around the batch mean

  # rows that can be adjusted (sva drops zero-variance rows; rows with too few
  # observations in a batch would make sva return NA everywhere -- we skip them)
  valid <- keep & is.finite(vp) & vp > 0 & rowSums(!is.finite(gamma.hat)) == 0 &
    rowSums(!is.finite(delta.hat)) == 0 & rowSums(nobs < 1) == 0
  if (verbose && any(zero))
    message(sprintf("%d rows uniform within a batch: not adjusted (as sva)", sum(zero)))
  if (verbose && any(keep & !valid))
    message(sprintf("%d rows with too few observed values in a batch: not adjusted", sum(keep & !valid)))
  if (!any(valid)) stop("no row can be adjusted")

  # ---- empirical Bayes hyperpriors and it.sol, vectorised over rows ----
  gh <- gamma.hat[valid, , drop = FALSE]; dh <- delta.hat[valid, , drop = FALSE]
  gamma.bar <- colMeans(gh)
  t2 <- matrixStats::colVars(gh)
  dm <- colMeans(dh); ds2 <- matrixStats::colVars(dh)
  a.prior <- (2 * ds2 + dm^2) / ds2
  b.prior <- (dm * ds2 + dm^3) / ds2
  gs <- dstar <- matrix(NA_real_, nrow(mbar), nb)
  iters <- integer(nb)
  postmean <- function(g.hat, g.bar, n, d.star, t2) (t2 * n * g.hat + d.star * g.bar) / (t2 * n + d.star)
  for (i in seq_len(nb)) {
    g.hat <- gh[, i]
    if (mean.only) {
      gs[valid, i] <- postmean(g.hat, gamma.bar[i], 1, 1, t2[i])
      dstar[valid, i] <- 1
      next
    }
    n <- nobs[valid, i]; ss <- SS[valid, i]; mb <- mbar[valid, i]
    g.old <- g.hat; d.old <- dh[, i]
    change <- 1; count <- 0L
    while (change > 1e-4) {                             # sva::it.sol, conv = 1e-4
      g.new <- postmean(g.hat, gamma.bar[i], n, d.old, t2[i])
      sum2 <- ss + n * (mb - g.new)^2
      d.new <- (0.5 * sum2 + b.prior[i]) / (n / 2 + a.prior[i] - 1)
      change <- max(abs(g.new - g.old) / g.old, abs(d.new - d.old) / d.old, na.rm = TRUE)
      g.old <- g.new; d.old <- d.new
      count <- count + 1L
      if (count > 1e4) { warning("it.sol did not converge for batch ", levels(batch)[i]); break }
    }
    iters[i] <- count
    gs[valid, i] <- g.new; dstar[valid, i] <- d.new
  }
  if (!is.null(ref)) { gs[, ref] <- 0; dstar[, ref] <- 1 }
  bd1 <- batch.design[vapply(batches, `[`, 1L, 1L), , drop = FALSE]   # one design row per batch
  Gadj <- gs %*% t(bd1)                                 # value subtracted from s.data per batch

  # ---- pass 2: write the adjusted matrix ----
  pass2 <- function(m) {
    r0 <- attr(m, "row_start") %||% 1
    idx <- r0:(r0 + nrow(m) - 1L)
    m0 <- m
    m <- tf(m)
    st <- stand_mean(Bhat[idx, , drop = FALSE])
    s <- (m - st) / sd[idx]
    for (i in seq_len(nb)) {
      b <- batches[[i]]
      s[, b] <- (s[, b, drop = FALSE] - Gadj[idx, i]) / sqrt(dstar[idx, i])
    }
    out <- itf(s * sd[idx] + st)
    if (!is.null(ref)) out[, refcols] <- m0[, refcols]
    bad <- !valid[idx]
    if (any(bad)) out[bad, ] <- m0[bad, , drop = FALSE]
    dimnames(out) <- dimnames(m0)
    out
  }
  res <- pf_map(x, pass2, path, dtype = dtype, plan = plan, verbose = verbose)
  sm <- function(M) { M <- M[valid, , drop = FALSE]; colnames(M) <- levels(batch)
    apply(M, 2, stats::quantile, probs = c(0, 0.25, 0.5, 0.75, 1), names = TRUE) }
  attr(res, "combat") <- list(
    batches = levels(batch), n.batches = stats::setNames(n.batches, levels(batch)),
    mean.only = mean.only, ref.batch = ref.batch, transform = transform,
    gamma.bar = stats::setNames(gamma.bar, levels(batch)), t2 = stats::setNames(t2, levels(batch)),
    a.prior = stats::setNames(a.prior, levels(batch)), b.prior = stats::setNames(b.prior, levels(batch)),
    iterations = stats::setNames(iters, levels(batch)),
    gamma.star = sm(gs), delta.star = sm(dstar),
    n.adjusted = sum(valid), n.zero.var = sum(zero), n.skipped = sum(keep & !valid),
    missing.values = NAs)
  res
}
