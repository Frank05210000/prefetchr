# Robust linear regression (M-estimation, IRLS) for every row of a .pfm file,
# vectorised across all rows of a chunk. Reproduces
#   MASS::rlm(y ~ design - 1, psi = psi.huber / psi.bisquare, method = "M",
#             scale.est = "MAD", init = "ls", maxit, acc)
# followed by summary.rlm() (method "XtX"), for each row.

# MASS weight functions: psi(u) / u (deriv = 0) and psi'(u) (deriv = 1)
.rlm_w <- function(u, psi, k) {
  if (psi == "huber") pmin(k / abs(u), 1) else (1 - pmin(abs(u / k), 1)^2)^2
}
.rlm_dpsi <- function(u, psi, k) {
  if (psi == "huber") (abs(u) <= k) + 0 else { t <- (u / k)^2; ifelse(t < 1, (1 - t) * (1 - 5 * t), 0) }
}

# Solve G_r beta_r = b_r for every row r at once (batched Cholesky).
# G: m x p^2 (column (i-1)*p + j holds element [i, j]); b: m x p.
.batch_chol_solve <- function(G, b, p) {
  L <- matrix(0, nrow(G), p * p)
  ix <- function(i, j) (i - 1L) * p + j
  for (i in seq_len(p)) for (j in seq_len(i)) {
    s <- G[, ix(i, j)]
    if (j > 1L) for (k in seq_len(j - 1L)) s <- s - L[, ix(i, k)] * L[, ix(j, k)]
    L[, ix(i, j)] <- if (i == j) sqrt(s) else s / L[, ix(j, j)]
  }
  z <- matrix(0, nrow(G), p)
  for (i in seq_len(p)) {
    s <- b[, i]
    if (i > 1L) for (k in seq_len(i - 1L)) s <- s - L[, ix(i, k)] * z[, k]
    z[, i] <- s / L[, ix(i, i)]
  }
  x <- matrix(0, nrow(G), p)
  for (i in rev(seq_len(p))) {
    s <- z[, i]
    if (i < p) for (k in (i + 1L):p) s <- s - L[, ix(k, i)] * x[, k]
    x[, i] <- s / L[, ix(i, i)]
  }
  x
}

# Vectorised IRLS on complete rows. Y: m x n (no NA). Returns estimate, se, conv, iter for coef j.
# Works on the transpose (samples x rows): BLAS is much faster with a short, wide result
# (p^2 x m) than with a tall, thin one (m x p^2).
.rlm_irls <- function(Y, S, psi, k, maxit, acc) {
  Q <- S$Q; Qt <- t(Q); p <- S$p; n <- nrow(Q); m <- nrow(Y)
  Yt <- t(Y)                                     # n x m
  gam <- Qt %*% Yt                               # OLS in orthonormal basis (init = "ls"), p x m
  R <- Yt - Q %*% gam                            # residuals, n x m
  scale <- rep(NA_real_, m); conv <- logical(m); iter <- integer(m)
  act <- seq_len(m)
  for (it in seq_len(maxit)) {
    if (!length(act)) break
    Ra <- R[, act, drop = FALSE]
    s <- matrixStats::colMedians(abs(Ra)) / 0.6745
    zero <- !(s > 0)
    if (any(zero)) {                             # MASS: scale == 0 -> stop, counted converged
      zi <- act[zero]; conv[zi] <- TRUE; iter[zi] <- it; scale[zi] <- s[zero]
      act <- act[!zero]; Ra <- Ra[, !zero, drop = FALSE]; s <- s[!zero]
      if (!length(act)) break
    }
    scale[act] <- s
    W <- .rlm_w(Ra / rep(s, each = n), psi, k)   # psi(u)/u
    Ya <- Yt[, act, drop = FALSE]
    G <- S$Zt %*% W                              # Q'WQ for every row, p^2 x m
    b <- Qt %*% (W * Ya)                         # Q'Wy, p x m
    ga <- t(.batch_chol_solve(t(G), t(b), p))
    Rn <- Ya - Q %*% ga
    delta <- sqrt(colSums((Ra - Rn)^2) / pmax(1e-20, colSums(Ra^2)))
    R[, act] <- Rn; gam[, act] <- ga; iter[act] <- it
    done <- delta <= acc
    done[is.na(done)] <- FALSE
    conv[act[done]] <- TRUE
    act <- act[!done]
  }
  # summary.rlm (method "XtX", no case weights)
  U <- R / rep(scale, each = n)
  w <- .rlm_w(U, psi, k)
  Ssq <- colSums((R * w)^2) / (n - p)
  pp <- .rlm_dpsi(U, psi, k)
  mn <- colMeans(pp)
  kappa <- 1 + p * matrixStats::colVars(pp) / (n * mn^2)
  stddev <- sqrt(Ssq) * (kappa / mn)
  est <- drop(crossprod(S$Rinv[, S$j], gam))     # beta = gamma %*% Rinv, coefficient j
  se <- stddev * S$rowlen
  list(estimate = est, se = se, conv = conv, iter = iter)
}

.rlm_fallback <- function(y, X, j, psi, k, maxit, acc) {
  ok <- !is.na(y)
  na <- c(estimate = NA, se = NA, t = NA, p = NA, converged = NA, iterations = NA)
  if (sum(ok) <= ncol(X)) return(na)
  Xo <- X[ok, , drop = FALSE]
  if (qr(Xo)$rank < ncol(X)) return(na)
  fit <- tryCatch(suppressWarnings(
    if (psi == "huber") MASS::rlm(Xo, y[ok], psi = MASS::psi.huber, k = k, maxit = maxit, acc = acc)
    else MASS::rlm(Xo, y[ok], psi = MASS::psi.bisquare, c = k, maxit = maxit, acc = acc)),
    error = function(e) NULL)
  if (is.null(fit)) return(na)
  cf <- summary(fit)$coefficients
  tt <- cf[j, 3]
  c(estimate = cf[j, 1], se = cf[j, 2], t = tt, p = 2 * stats::pt(-abs(tt), sum(ok) - ncol(X)),
    converged = fit$converged, iterations = length(fit$conv))
}

#' Per-row robust linear regression (M-estimator, IRLS vectorised across rows).
#'
#' See man/pf_rlm.Rd.
pf_rlm <- function(x, design, coef = 2L, psi = c("huber", "bisquare"), k = 1.345,
                   maxit = 20, acc = 1e-4, transform = c("none", "M"), clamp = 1e-4,
                   plan = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  psi <- match.arg(psi)
  transform <- match.arg(transform)
  if (psi == "bisquare" && missing(k)) k <- 4.685          # MASS::psi.bisquare default c
  X <- as.matrix(design); storage.mode(X) <- "double"
  n <- nrow(X); p <- ncol(X)
  if (n != x$ncol) stop("design must have ncol(x) rows")
  j <- if (is.character(coef)) match(coef, colnames(X)) else as.integer(coef)
  if (length(j) != 1 || is.na(j) || j < 1 || j > p) stop("coef must name one column of design")
  qx <- qr(X)
  if (qx$rank < p) stop("design is not of full rank")
  if (n <= p) stop("need more samples than design columns")
  piv <- qx$pivot
  Q <- qr.Q(qx); Rm <- qr.R(qx)
  Rinv <- matrix(0, p, p); Rinv[, piv] <- t(backsolve(Rm, diag(p)))   # beta = gamma %*% Rinv
  XtXi <- chol2inv(chol(crossprod(X)))
  S <- list(Q = Q, p = p, j = j, Rinv = Rinv,
            Zt = t(Q[, rep(seq_len(p), each = p), drop = FALSE] * Q[, rep(seq_len(p), p), drop = FALSE]),
            rowlen = sqrt(XtXi[j, j]))
  maxit <- as.integer(maxit)

  f <- function(m) {
    if (transform == "M") { m <- pmin(pmax(m, clamp), 1 - clamp); m <- log2(m / (1 - m)) }
    nr <- nrow(m)
    out <- matrix(NA_real_, nr, 6, dimnames = list(NULL, c("estimate", "se", "t", "p", "converged", "iterations")))
    good <- is.finite(rowSums(m))
    if (any(good)) {
      r <- .rlm_irls(if (all(good)) m else m[good, , drop = FALSE], S, psi, k, maxit, acc)
      tt <- r$estimate / r$se
      out[good, ] <- cbind(r$estimate, r$se, tt, 2 * stats::pt(-abs(tt), n - p), r$conv, r$iter)
    }
    for (i in which(!good)) {
      y <- m[i, ]; y[!is.finite(y)] <- NA
      out[i, ] <- .rlm_fallback(y, X, j, psi, k, maxit, acc)
    }
    out
  }
  if (!requireNamespace("MASS", quietly = TRUE)) {
    f0 <- f
    f <- function(m) { if (!all(is.finite(m))) stop("pf_rlm: rows with NA need the MASS package"); f0(m) }
  }
  plan <- plan %||% pf_plan(x, f, verbose = FALSE)
  res <- pf_apply(x, f, plan = plan, combine = rbind, verbose = verbose)
  data.frame(estimate = res[, 1], se = res[, 2], t = res[, 3], p = res[, 4],
             converged = as.logical(res[, 5]), iterations = as.integer(res[, 6]),
             row.names = x$dimnames[[1]])
}
