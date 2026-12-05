#' Is an Apple Metal GPU available? Returns name, buffer limits, unified memory.
pf_gpu_info <- function() {
  if (Sys.info()[["sysname"]] != "Darwin") return(list(available = FALSE, message = "Metal needs macOS"))
  .Call(C_pf_gpu_info)
}

.gpu_check <- function(x) {
  if (is.character(x)) x <- pfm_open(x)
  if (!isTRUE(pf_gpu_info()$available)) stop("no Metal GPU available")
  if (x$dtype != "float32") stop("the GPU backend reads float32 files; rewrite with pfm_write(..., dtype = \"float32\")")
  x
}

.transform_code <- function(transform) switch(match.arg(transform, c("M", "none")), M = 1L, none = 0L)

.gpu_chunk <- function(x, mb) .round_chunk(x, mb * 2^20 / (4 * x$ncol))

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
  nocache <- nocache %||% (x$nrow * x$ncol * 4 > 0.5 * pf_sysinfo()$available_ram)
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
              x$nrow * x$ncol * 4 / 1e9, st[["wall_seconds"]], x$nrow * x$ncol * 4 / 1e9 / st[["wall_seconds"]],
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
  nocache <- nocache %||% (x$nrow * x$ncol * 4 > 0.5 * pf_sysinfo()$available_ram)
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
