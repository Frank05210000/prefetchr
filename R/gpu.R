#' Is an Apple Metal GPU available? Returns name, buffer limits, unified memory.
pf_gpu_info <- function() {
  if (Sys.info()[["sysname"]] != "Darwin") return(list(available = FALSE, message = "Metal needs macOS"))
  .Call(C_pf_gpu_info)
}

.gpu_check <- function(x) {
  if (is.character(x)) x <- pfm_open(x)
  if (!isTRUE(pf_gpu_info()$available)) stop("no Metal GPU available")
  if (!x$dtype %in% c("float32", "uint16")) stop("the GPU backend reads float32 or uint16 files; rewrite with pfm_write(..., dtype = \"float32\")")
  x
}

.transform_code <- function(transform) switch(match.arg(transform, c("M", "none")), M = 1L, none = 0L)

.gpu_chunk <- function(x, mb) .round_chunk(x, mb * 2^20 / (4 * x$ncol))   # mb of float32 work per chunk
.disk_bytes <- function(x) x$nrow * x$ncol * .esize(x$dtype)

#' GPU linear model for every row (same model as limma::lmFit with method "ls").
#'
#' Each row is (optionally) turned from beta into M = log2(b / (1 - b)), clamped
#' to [clamp, 1 - clamp], then fitted by least squares in float32 with Kahan
#' summation on the GPU. Rows with NA/NaN are refitted on the CPU with limma.
#' Returns an MArrayLM ready for limma::eBayes().
pf_gpu_lmfit <- function(x, design, transform = c("M", "none"), clamp = 1e-3,
                         chunk_mb = 128, depth = 3L, nocache = NULL, verbose = FALSE) {
  x <- .gpu_check(x)
  design <- as.matrix(design)
  if (nrow(design) != x$ncol) stop("design must have ncol(x) rows")
  qrX <- qr(design)
  if (qrX$rank < ncol(design)) stop("design is not of full rank")
  Q <- qr.Q(qrX)
  XtXinv <- chol2inv(qr.R(qrX))[order(qrX$pivot), order(qrX$pivot)]
  H <- design %*% XtXinv                         # coefficients = M %*% H
  nocache <- nocache %||% (.disk_bytes(x) > 0.5 * pf_sysinfo()$available_ram)
  tc <- .transform_code(transform)
  r <- .Call(C_pf_gpu_ols, x$path, Q, H, .gpu_chunk(x, chunk_mb), as.integer(depth), isTRUE(nocache),
             tc, as.double(clamp))
  p <- ncol(design); N <- x$nrow
  coef <- r$coefficients
  dimnames(coef) <- list(x$dimnames[[1]], colnames(design))
  su <- matrix(sqrt(diag(XtXinv)), N, p, byrow = TRUE, dimnames = dimnames(coef))
  fit <- list(coefficients = coef, stdev.unscaled = su, sigma = r$sigma,
              df.residual = rep(x$ncol - p, N), cov.coefficients = XtXinv,
              pivot = qrX$pivot, rank = p, Amean = r$Amean, method = "ls", design = design)
  names(fit$sigma) <- names(fit$Amean) <- x$dimnames[[1]]
  bad <- which(r$flag)
  if (length(bad)) {                              # rows with missing values: limma on CPU
    if (!requireNamespace("limma", quietly = TRUE)) stop("rows with NA need limma for the CPU refit")
    m <- pfm_read(x, bad)
    if (tc == 1L) { m <- pmin(pmax(m, clamp), 1 - clamp); m <- log2(m / (1 - m)) }
    f2 <- limma::lmFit(m, design)
    fit$coefficients[bad, ] <- f2$coefficients
    fit$stdev.unscaled[bad, ] <- f2$stdev.unscaled
    fit$sigma[bad] <- f2$sigma
    fit$df.residual[bad] <- f2$df.residual
    fit$Amean[bad] <- f2$Amean
  }
  .pf_env$last_stats <- c(as.list(r$stats), list(cpu_refit_rows = length(bad)))
  if (verbose) .gpu_report(r$stats, x, length(bad))
  if (requireNamespace("limma", quietly = TRUE)) methods::new("MArrayLM", fit) else fit
}

.gpu_report <- function(st, x, nbad) {
  cat(sprintf("[prefetchr GPU] %.2f GB in %.2f s wall (%.2f GB/s) | SSD read %.2f s, GPU busy %.2f s, waited for SSD %.2f s | CPU refit rows %d\n",
              .disk_bytes(x) / 1e9, st[["wall_seconds"]], .disk_bytes(x) / 1e9 / st[["wall_seconds"]],
              st[["io_seconds"]], st[["gpu_seconds"]], st[["wait_seconds"]], nbad))
}

.perm_matrix <- function(group, B, seed) {
  group <- factor(group)
  if (nlevels(group) != 2) stop("group must have two levels")
  g2 <- as.numeric(group == levels(group)[2])
  set.seed(seed)
  cbind(g2, vapply(seq_len(B), function(b) sample(g2), numeric(length(g2))))
}

#' GPU permutation test (Welch t, two groups) for every row.
#' Column 1 of the permutation matrix is the observed grouping; p = (count + 1) / (B + 1).
#' Rows with NA/NaN return NA.
pf_gpu_permtest <- function(x, group, B = 1000L, transform = c("M", "none"), clamp = 1e-3,
                            seed = 1L, tol = 1e-5, chunk_mb = 64, depth = 3L, nocache = NULL,
                            verbose = FALSE) {
  x <- .gpu_check(x)
  P <- .perm_matrix(group, B, seed)
  if (nrow(P) != x$ncol) stop("group must have length ncol(x)")
  nocache <- nocache %||% (.disk_bytes(x) > 0.5 * pf_sysinfo()$available_ram)
  r <- .Call(C_pf_gpu_perm, x$path, P, .gpu_chunk(x, chunk_mb), as.integer(depth), isTRUE(nocache),
             .transform_code(transform), as.double(clamp), as.double(tol))
  out <- data.frame(t = r$t, count = r$count, p = (r$count + 1) / (B + 1), row.names = x$dimnames[[1]])
  out[r$flag, c("count", "p")] <- NA
  .pf_env$last_stats <- as.list(r$stats)
  if (verbose) .gpu_report(r$stats, x, 0L)
  out
}

#' CPU version of pf_gpu_permtest (same permutations, double precision, BLAS),
#' streamed with pf_apply. Use it to check GPU results or on machines without a GPU.
pf_permtest <- function(x, group, B = 1000L, transform = c("M", "none"), clamp = 1e-3,
                        seed = 1L, tol = 1e-5, plan = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  P <- .perm_matrix(group, B, seed)
  tc <- .transform_code(transform)
  n2 <- sum(P[, 1]); n1 <- nrow(P) - n2
  f <- function(m) {
    if (tc == 1L) { m <- pmin(pmax(m, clamp), 1 - clamp); m <- log2(m / (1 - m)) }
    bad <- !is.finite(rowSums(m))
    m[bad, ] <- 0
    m <- m - rowMeans(m)
    S1 <- m %*% P; S2 <- (m * m) %*% P
    T2 <- rowSums(m * m)
    s1 <- -S1; q1 <- T2 - S2
    v1 <- (q1 - s1^2 / n1) / (n1 - 1); v2 <- (S2 - S1^2 / n2) / (n2 - 1)
    t <- (S1 / n2 - s1 / n1) / sqrt(v1 / n1 + v2 / n2)
    cnt <- rowSums(abs(t[, -1, drop = FALSE]) >= abs(t[, 1]) * (1 - tol))
    r <- cbind(t = t[, 1], count = cnt)
    r[bad, ] <- NA
    r
  }
  s <- pf_apply(x, f, plan = plan, combine = rbind, verbose = verbose)
  data.frame(t = s[, "t"], count = s[, "count"], p = (s[, "count"] + 1) / (B + 1), row.names = x$dimnames[[1]])
}

# Projection matrix for the Freedman-Lane test (see pf_permtest_lm).
.fl_setup <- function(design, coef, B, seed) {
  design <- as.matrix(design); n <- nrow(design)
  j <- if (is.character(coef)) match(coef, colnames(design)) else as.integer(coef)
  if (length(j) != 1 || is.na(j)) stop("coef must name one column of design")
  x <- design[, j]; Z <- design[, -j, drop = FALSE]
  qz <- qr(Z)
  if (max(abs(qr.resid(qz, rep(1, n)))) > 1e-8) stop("design must contain an intercept")
  if (qr(design)$rank < ncol(design)) stop("design is not of full rank")
  Qz <- qr.Q(qz)[, seq_len(qz$rank), drop = FALSE]
  Rz <- function(v) v - Qz %*% crossprod(Qz, v)
  xt <- as.vector(Rz(x)); sx <- sum(xt^2)
  Zc <- scale(Z, center = TRUE, scale = FALSE)                 # covariates without the intercept direction
  qc <- qr(Zc); q <- qc$rank
  Qc <- if (q) qr.Q(qc)[, seq_len(q), drop = FALSE] else matrix(0, n, 0)
  set.seed(seed)
  perms <- c(list(seq_len(n)), replicate(B, sample.int(n), simplify = FALSE))
  A <- do.call(cbind, lapply(perms, function(pm) { inv <- order(pm); Rz(cbind(xt[inv], Qc[inv, , drop = FALSE])) }))
  A <- cbind(A, Qc)
  list(A = A, B1 = B + 1L, q = q, sx = sx, df = n - qr(design)$rank)
}

#' Permutation test of one coefficient in a linear model with covariates
#' (Freedman-Lane: residuals of the covariate-only model are permuted).
#' Same t statistic as an ordinary least-squares fit of each row; p = (count + 1) / (B + 1).
pf_permtest_lm <- function(x, design, coef = 2L, B = 1000L, transform = c("M", "none"), clamp = 1e-4,
                           seed = 1L, tol = 1e-5, gpu = NULL, chunk_mb = 128, depth = 3L,
                           nocache = NULL, plan = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  if (nrow(as.matrix(design)) != x$ncol) stop("design must have ncol(x) rows")
  S <- .fl_setup(design, coef, B, seed)
  tc <- .transform_code(transform)
  gpu <- gpu %||% (x$dtype %in% c("float32", "uint16") && isTRUE(pf_gpu_info()$available))
  if (gpu) {
    x <- .gpu_check(x)
    nocache <- nocache %||% (.disk_bytes(x) > 0.5 * pf_sysinfo()$available_ram)
    NC <- ncol(S$A)
    rows <- .round_chunk(x, chunk_mb * 2^20 / (4 * (NC + 2 * x$ncol)))   # GPU scratch ~ chunk_mb
    r <- .Call(C_pf_gpu_flperm, x$path, S$A, S$B1, S$q, S$sx, as.double(S$df), rows, as.integer(depth),
               isTRUE(nocache), tc, as.double(clamp), as.double(tol))
    .pf_env$last_stats <- as.list(r$stats)
    if (verbose) .gpu_report(r$stats, x, 0L)
    tt <- r$t; cnt <- r$count; bad <- r$flag
  } else {
    A <- S$A; q1 <- S$q + 1L; B1 <- S$B1; toff <- B1 * q1
    f <- function(m) {
      if (tc == 1L) { m <- pmin(pmax(m, clamp), 1 - clamp); m <- log2(m / (1 - m)) }
      bad <- !is.finite(rowSums(m)); m[bad, ] <- 0
      m <- m - rowMeans(m)
      G <- m %*% A
      Tt <- rowSums(m * m) - if (S$q) rowSums(G[, toff + seq_len(S$q), drop = FALSE]^2) else 0
      a <- G[, (seq_len(B1) - 1L) * q1 + 1L, drop = FALSE]
      cc <- 0
      for (k in seq_len(S$q)) cc <- cc + G[, (seq_len(B1) - 1L) * q1 + 1L + k, drop = FALSE]^2
      t <- (a / S$sx) / sqrt(pmax(Tt - cc - a^2 / S$sx, 1e-300) / (S$df * S$sx))
      cnt <- rowSums(abs(t[, -1, drop = FALSE]) >= abs(t[, 1]) * (1 - tol))
      cbind(t = t[, 1], count = cnt, bad = bad)
    }
    plan <- plan %||% pf_plan(x, f, verbose = FALSE)
    s <- pf_apply(x, f, plan = plan, combine = rbind, verbose = verbose)
    tt <- s[, "t"]; cnt <- s[, "count"]; bad <- s[, "bad"] == 1
  }
  out <- data.frame(t = tt, count = cnt, p = (cnt + 1) / (B + 1), row.names = x$dimnames[[1]])
  out[bad, ] <- NA
  attr(out, "df") <- S$df
  out
}
