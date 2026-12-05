# Whole-matrix computations done chunk by chunk: sample x sample cross-products are
# summed over row chunks, so PCA of samples and sample correlations never need the
# full matrix in memory (only an n x n accumulator per worker).

# Stream every chunk through FUN and add up the results (one accumulator per task).
.pf_reduce <- function(x, FUN, plan = NULL, chunks = NULL) {
  if (is.null(plan)) plan <- pf_plan(x, function(m) { FUN(m); NULL }, verbose = FALSE)
  plan$chunk_rows <- .round_chunk(x, plan$chunk_rows)
  W <- as.integer(plan$workers %||% 1L)
  nch <- ceiling(x$nrow / plan$chunk_rows)
  idx <- chunks %||% seq_len(nch)
  if (!length(idx)) return(NULL)
  one <- function(ch) {
    s <- pf_stream(x, plan$chunk_rows, plan$depth %||% 2L, plan$io_threads %||% 1L, plan$nocache %||% FALSE, ch)
    on.exit(pf_close(s))
    acc <- NULL
    for (i in seq_along(ch)) {
      r <- FUN(pf_next(s, dimnames = FALSE))
      if (!is.null(r)) acc <- if (is.null(acc)) r else Map(`+`, acc, r)
    }
    acc
  }
  t0 <- proc.time()[["elapsed"]]
  res <- if (W <= 1L || length(idx) <= 1L) list(one(idx)) else {
    tasks <- split(idx, cut(seq_along(idx), min(length(idx), W * 2L), labels = FALSE))
    r <- parallel::mclapply(tasks, one, mc.cores = W, mc.preschedule = FALSE)
    bad <- vapply(r, function(z) inherits(z, "try-error"), logical(1))
    if (any(bad)) stop("worker failed: ", as.character(r[[which(bad)[1]]]))
    r
  }
  res <- Filter(Negate(is.null), res)
  .pf_env$last_stats <- list(wall_seconds = proc.time()[["elapsed"]] - t0, workers = W, chunks = length(idx))
  if (!length(res)) NULL else Reduce(function(a, b) Map(`+`, a, b), res)
}

.as_transform <- function(transform, clamp) {
  if (is.null(transform)) return(identity)
  if (is.function(transform)) return(transform)
  switch(match.arg(transform, c("M", "none")),
         M = function(b) { b <- pmin(pmax(b, clamp), 1 - clamp); log2(b / (1 - b)) },
         none = identity)
}

# Row filter: rows with any NA are dropped; optional row subset (logical over all rows).
.chunk_rows_ok <- function(m, keep) {
  ok <- !is.na(rowSums(m))
  if (!is.null(keep)) {
    r0 <- attr(m, "row_start")
    ok <- ok & keep[r0:(r0 + nrow(m) - 1L)]
  }
  ok
}

.chunks_with <- function(x, keep, plan) {
  if (is.null(keep)) return(NULL)
  cr <- .round_chunk(x, plan$chunk_rows)
  which(tabulate(ceiling(which(keep) / cr), ceiling(x$nrow / cr)) > 0)
}

#' Row variances of a .pfm file (after an optional transform), streamed.
pf_rowvars <- function(x, transform = NULL, clamp = 1e-4, plan = NULL) {
  if (is.character(x)) x <- pfm_open(x)
  tf <- .as_transform(transform, clamp)
  pf_apply(x, function(m) matrixStats::rowVars(tf(m), na.rm = TRUE), plan = plan)
}

#' PCA of the samples (columns) of a .pfm file without loading it: the n x n Gram
#' matrix of row-centred (optionally row-scaled) data is accumulated over chunks.
#' Same result as prcomp(t(X[rows, ]), center = TRUE, scale. = scale) up to signs.
pf_pca <- function(x, k = 10L, top = NULL, rows = NULL, transform = NULL, clamp = 1e-4,
                   scale = FALSE, rotation = FALSE, plan = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  tf <- .as_transform(transform, clamp)
  n <- x$ncol
  keep <- NULL
  if (!is.null(rows)) { keep <- rep(FALSE, x$nrow); keep[rows] <- TRUE }
  if (!is.null(top)) {                                   # first pass: the most variable rows
    v <- pf_rowvars(x, tf, plan = plan)
    if (!is.null(keep)) v[!keep] <- NA
    keep <- rep(FALSE, x$nrow); keep[order(v, decreasing = TRUE, na.last = NA)[seq_len(min(top, sum(!is.na(v))))]] <- TRUE
  }
  prep <- function(m) {
    m <- tf(m)
    ok <- .chunk_rows_ok(m, keep)
    m <- m[ok, , drop = FALSE]
    if (!nrow(m)) return(NULL)
    m <- m - rowMeans(m)
    if (scale) { s <- sqrt(rowSums(m * m) / (n - 1)); s[s == 0] <- 1; m <- m / s }
    m
  }
  if (is.null(plan)) plan <- pf_plan(x, function(m) crossprod(m), verbose = FALSE)
  chunks <- .chunks_with(x, keep, plan)
  t0 <- proc.time()[["elapsed"]]
  acc <- .pf_reduce(x, function(m) { m <- prep(m); if (is.null(m)) NULL else list(G = crossprod(m), n = nrow(m)) },
                    plan, chunks)
  e <- eigen(acc$G, symmetric = TRUE)
  k <- min(k, n)
  lam <- pmax(e$values, 0)
  out <- list(sdev = sqrt(lam / (n - 1)), x = sweep(e$vectors[, seq_len(k), drop = FALSE], 2, sqrt(lam[seq_len(k)]), "*"),
              var_explained = lam / sum(lam), n_rows = acc$n)
  dimnames(out$x) <- list(x$dimnames[[2]], paste0("PC", seq_len(k)))
  if (rotation) {                                         # second pass: row loadings
    U <- sweep(e$vectors[, seq_len(k), drop = FALSE], 2, sqrt(pmax(lam[seq_len(k)], 1e-300)), "/")
    rot <- pf_apply(x, function(m) {
      r0 <- attr(m, "row_start"); pm <- prep(m)
      ok <- .chunk_rows_ok(tf(m), keep)
      if (is.null(pm)) return(NULL)
      structure(pm %*% U, dimnames = list(rownames(m)[ok], NULL))
    }, plan = plan, chunks = chunks, combine = rbind)
    colnames(rot) <- colnames(out$x)
    out$rotation <- rot
  }
  if (verbose) cat(sprintf("[pf_pca] %d samples, %d rows used, %.1f s; PC1-3 explain %s%%\n", n, acc$n,
                           proc.time()[["elapsed"]] - t0, paste(round(100 * out$var_explained[1:3], 1), collapse = "/")))
  class(out) <- "pf_pca"
  out
}

#' Sample x sample correlation (or covariance) over all rows, in one streamed pass.
pf_cor <- function(x, transform = NULL, clamp = 1e-4, rows = NULL, cov = FALSE, plan = NULL) {
  if (is.character(x)) x <- pfm_open(x)
  tf <- .as_transform(transform, clamp)
  keep <- NULL
  if (!is.null(rows)) { keep <- rep(FALSE, x$nrow); keep[rows] <- TRUE }
  if (is.null(plan)) plan <- pf_plan(x, function(m) crossprod(m), verbose = FALSE)
  acc <- .pf_reduce(x, function(m) {
    m <- tf(m); m <- m[.chunk_rows_ok(m, keep), , drop = FALSE]
    if (!nrow(m)) return(NULL)
    c0 <- colMeans(m); mc <- sweep(m, 2, c0)              # shift by the chunk mean for accuracy
    list(S = crossprod(mc), s = colSums(mc), c0n = c0 * nrow(m), n = nrow(m), c0 = outer(c0, c0) * nrow(m))
  }, plan, .chunks_with(x, keep, plan))
  N <- acc$n
  # Recombine chunk-shifted sums: sum (m_i m_j) = S + c0_i s_j + s_i c0_j + n c0_i c0_j (summed per chunk).
  # Done exactly by keeping the per-chunk terms: S_total = sum S + sum c0 c0' n (+ cross terms, which vanish
  # because sum over a chunk of mc is 0).
  tot <- acc$S + acc$c0
  mu <- acc$c0n / N
  C <- (tot - N * outer(mu, mu)) / (N - 1)
  dimnames(C) <- list(x$dimnames[[2]], x$dimnames[[2]])
  if (cov) C else stats::cov2cor(C)
}

print.pf_pca <- function(x, ...) {
  k <- ncol(x$x)
  cat(sprintf("pf_pca: %d samples, %d rows; variance explained by PC1-%d: %s%%\n", nrow(x$x), x$n_rows, min(k, 5),
              paste(round(100 * x$var_explained[seq_len(min(k, 5))], 1), collapse = ", ")))
  invisible(x)
}
