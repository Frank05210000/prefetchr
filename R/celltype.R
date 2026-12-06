# Reference-based cell-type deconvolution (EpiDISH::epidish) for a .pfm file.
# Only the reference CpGs are needed, so they are pulled out by row name with one
# streaming pass over the chunks that contain them; the per-sample fits then run
# in memory (and in parallel) on a tiny n_ref_cpg x n_samples matrix.
# Row extraction by name or index is already covered by pfm_read(x, rows = ) plus
# match() on dimnames(x)[[1]], so no separate pf_extract_rows() helper exists.

.celltype_ref <- function(ref) {
  if (is.matrix(ref) || is.data.frame(ref)) {
    ref <- as.matrix(ref)
    if (is.null(rownames(ref)) || is.null(colnames(ref))) stop("a user reference needs CpG rownames and cell-type colnames")
    storage.mode(ref) <- "double"
    return(ref)
  }
  # read the data without loading the EpiDISH namespace (that takes seconds)
  if (!nzchar(system.file(package = "EpiDISH"))) stop("ref = \"", ref, "\" needs the EpiDISH package (or pass a reference matrix)")
  nm <- switch(match.arg(ref, c("blood", "blood12")), blood = "centDHSbloodDMC.m", blood12 = "cent12CT.m")
  e <- new.env()
  suppressWarnings(utils::data(list = nm, package = "EpiDISH", envir = e))
  if (!exists(nm, envir = e, inherits = FALSE)) stop(nm, " is not in the installed EpiDISH data")
  get(nm, envir = e)
}

# One pass over only the chunks holding the wanted rows (sorted reads); returns
# rows in the order given.
.celltype_rows <- function(x, rows, plan) {
  cr <- .round_chunk(x, plan$chunk_rows %||% max(x$block_rows, 2^22 / (8 * x$ncol)))
  ch <- sort(unique((rows - 1) %/% cr + 1))
  srt <- sort(rows)
  parts <- pf_apply(x, function(m) {
    r0 <- attr(m, "row_start")
    k <- srt[srt >= r0 & srt < r0 + nrow(m)]
    m[k - r0 + 1, , drop = FALSE]
  }, plan = list(chunk_rows = cr, workers = min(as.integer(plan$workers %||% 1L), length(ch)),
                 depth = plan$depth %||% 2L, io_threads = plan$io_threads %||% 1L, nocache = plan$nocache %||% FALSE),
  chunks = ch, combine = rbind)
  parts[match(rows, srt), , drop = FALSE]
}

# Per-sample fits, identical to EpiDISH's DoRPC / DoCP / DoCBS (NA values in a
# sample are dropped for that sample, as rlm's default na.omit does).
.rpc_one <- function(y, ref, maxit) {
  ok <- !is.na(y)
  X <- cbind(1, ref[ok, , drop = FALSE])
  fit <- MASS::rlm(X, y[ok], maxit = maxit)
  cf <- fit$coefficients[-1]
  cf[cf < 0] <- 0
  c(cf / sum(cf), converged = fit$converged)
}

.cp_setup <- function(ref, constraint) {
  nCT <- ncol(ref)
  coe <- if (constraint == "inequality") c(-1, 0) else c(1, 1)
  list(A = cbind(rep(coe[1], nCT), diag(nCT)), b0 = c(coe[1], rep(0, nCT)), meq = coe[2],
       D = 2 * crossprod(ref))
}

.cp_one <- function(y, ref, qp) {
  ok <- !is.na(y)
  D <- if (all(ok)) qp$D else 2 * crossprod(ref[ok, , drop = FALSE])
  d <- as.vector(2 * crossprod(ref[ok, , drop = FALSE], y[ok]))
  quadprog::solve.QP(D, d, qp$A, qp$b0, meq = qp$meq)$solution
}

.cbs_one <- function(y, ref, nu.v) {
  ok <- !is.na(y)
  r <- ref[ok, , drop = FALSE]; yy <- y[ok]
  best <- NULL; best_rmse <- Inf; best_nu <- NA
  for (nu in nu.v) {
    s <- e1071::svm(x = r, y = yy, scale = TRUE, type = "nu-regression", kernel = "linear", nu = nu)
    cf <- as.vector(t(s$coefs) %*% s$SV)
    cf[cf < 0] <- 0
    cf <- cf / sum(cf)
    rmse <- sqrt(mean((yy - r %*% cf)^2))
    if (rmse < best_rmse) { best <- cf; best_rmse <- rmse; best_nu <- nu }
  }
  c(best, nu = best_nu)
}

#' Reference-based cell-type fractions (EpiDISH) for a .pfm beta-value file.
#' See man/pf_celltype.Rd.
pf_celltype <- function(x, ref = "blood", method = c("RPC", "CBS", "CP"),
                        constraint = c("inequality", "equality"), maxit = 50,
                        plan = NULL, verbose = FALSE, nu.v = c(0.25, 0.5, 0.75)) {
  if (is.character(x)) x <- pfm_open(x)
  if (!inherits(x, "pfm")) stop("x must be a pfm object or the path of a .pfm file")
  method <- match.arg(method)
  constraint <- match.arg(constraint)
  if (method == "RPC" && !requireNamespace("MASS", quietly = TRUE)) stop("method RPC needs the MASS package")
  if (method == "CP" && !requireNamespace("quadprog", quietly = TRUE)) stop("method CP needs the quadprog package")
  if (method == "CBS" && !requireNamespace("e1071", quietly = TRUE)) stop("method CBS needs the e1071 package")
  ref.m <- .celltype_ref(ref)
  rn <- x$dimnames[[1]]
  if (is.null(rn)) stop("the .pfm file has no row names, so reference CpGs cannot be matched")
  t0 <- proc.time()[["elapsed"]]

  map <- match(rownames(ref.m), rn)
  found <- !is.na(map)
  if (!any(found)) stop("none of the ", nrow(ref.m), " reference CpGs are in the file")
  ref2 <- ref.m[found, , drop = FALSE]
  plan <- if (is.null(plan)) list() else plan
  dat <- .celltype_rows(x, map[found], plan)
  dimnames(dat) <- list(rownames(ref2), x$dimnames[[2]])
  t_read <- proc.time()[["elapsed"]] - t0

  # parallel per-sample fits: data per worker is tiny (n_cpg x samples), so the
  # limit is fork overhead and free RAM (~150 MB budget per forked worker).
  nS <- ncol(dat)
  si <- pf_sysinfo()
  W <- as.integer(plan$workers %||% min(si$logical_cores, max(1, floor(si$available_ram / 150e6))))
  W <- max(1L, min(W, ceiling(nS / 4)))
  fit1 <- switch(method,
    RPC = function(s) .rpc_one(dat[, s], ref2, maxit),
    CP = { qp <- .cp_setup(ref2, constraint); function(s) .cp_one(dat[, s], ref2, qp) },
    CBS = function(s) .cbs_one(dat[, s], ref2, nu.v))
  run <- function(ss) suppressWarnings(lapply(ss, fit1))
  blocks <- split(seq_len(nS), cut(seq_len(nS), min(nS, W * 4L), labels = FALSE))
  res <- if (W > 1L) parallel::mclapply(blocks, run, mc.cores = W, mc.preschedule = FALSE) else lapply(blocks, run)
  bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), logical(1))
  if (any(bad)) stop("worker failed: ", as.character(res[bad][[1]]))
  out <- do.call(rbind, unlist(res, recursive = FALSE))
  nCT <- ncol(ref2)
  estF <- out[, seq_len(nCT), drop = FALSE]
  dimnames(estF) <- list(colnames(dat), colnames(ref2))
  r <- list(estF = estF, ref = ref2, dataREF = dat, n_cpg_used = sum(found),
            missing_cpg = rownames(ref.m)[!found])
  if (method == "RPC") {
    r$converged <- stats::setNames(out[, nCT + 1] == 1, colnames(dat))
    if (!all(r$converged)) warning(sum(!r$converged), " sample(s): rlm did not converge in ", maxit, " iterations")
  }
  if (method == "CBS") r$nu <- stats::setNames(out[, nCT + 1], colnames(dat))
  if (verbose) cat(sprintf("[prefetchr] pf_celltype %s: %d/%d reference CpGs, %d samples | read %.2f s, fit %.2f s (%d workers)\n",
                           method, sum(found), nrow(ref.m), nS, t_read, proc.time()[["elapsed"]] - t0 - t_read, W))
  r
}
