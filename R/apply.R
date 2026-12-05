.auto_combine <- function(first) {
  if (is.null(first)) return(function(...) NULL)
  if (is.matrix(first) || is.data.frame(first)) return(rbind)
  if (is.atomic(first)) return(c)
  function(...) list(...)
}

.run_range <- function(x, FUN, args, plan, chunks) {
  s <- pf_stream(x, plan$chunk_rows, plan$depth, plan$io_threads, plan$nocache, chunks)
  on.exit(pf_close(s))
  out <- vector("list", length(chunks))
  t_fun <- 0
  for (i in seq_along(chunks)) {
    m <- pf_next(s)
    t0 <- proc.time()[["elapsed"]]
    r <- do.call(FUN, c(list(m), args))
    t_fun <- t_fun + proc.time()[["elapsed"]] - t0
    rm(m)
    if (!is.null(r)) out[[i]] <- r
  }
  st <- pf_stream_stats(s)
  st$fun_seconds <- t_fun
  list(out = out, stats = st)
}

#' Apply FUN to every row chunk of a .pfm file, streaming from SSD with prefetch.
#'
#' FUN(chunk, ...) receives a double matrix (rows = a contiguous block of rows,
#' attribute "row_start" gives its first row). Results are combined in row order.
#' @param plan NULL (auto, see pf_plan) or a list/pf_plan with chunk_rows,
#'   workers, depth, io_threads, nocache.
pf_apply <- function(x, FUN, ..., plan = NULL, combine = NULL, chunks = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  FUN <- match.fun(FUN)
  args <- list(...)
  if (is.null(plan)) plan <- do.call(pf_plan, c(list(x, FUN), args, list(verbose = verbose)))
  plan$chunk_rows <- .round_chunk(x, plan$chunk_rows)
  plan$depth <- plan$depth %||% 2L
  plan$io_threads <- plan$io_threads %||% 1L
  plan$nocache <- plan$nocache %||% FALSE
  W <- as.integer(plan$workers %||% 1L)
  nch <- ceiling(x$nrow / plan$chunk_rows)
  idx <- chunks %||% seq_len(nch)
  t0 <- proc.time()[["elapsed"]]
  if (W <= 1L || length(idx) <= 1L) {
    res <- list(.run_range(x, FUN, args, plan, idx))
  } else {
    ntask <- min(length(idx), W * (plan$tasks_per_worker %||% 4L))
    tasks <- split(idx, cut(seq_along(idx), ntask, labels = FALSE))
    res <- parallel::mclapply(tasks, function(ch) .run_range(x, FUN, args, plan, ch),
                              mc.cores = W, mc.preschedule = FALSE)
    bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), logical(1))
    if (any(bad)) {
      msg <- res[bad][[1]]
      stop("worker failed: ", if (inherits(msg, "try-error")) as.character(msg) else "no result (killed? out of memory?)")
    }
  }
  wall <- proc.time()[["elapsed"]] - t0
  out <- unname(unlist(unname(lapply(res, `[[`, "out")), recursive = FALSE))
  st <- Reduce(function(a, b) Map(`+`, a, b), lapply(res, `[[`, "stats"))
  st$wall_seconds <- wall
  st$workers <- W
  combine <- combine %||% .auto_combine(out[[1]])
  r <- do.call(combine, out)
  if (verbose) .report(st, x)
  .pf_env$last_stats <- st
  r
}

.pf_env <- new.env(parent = emptyenv())

#' Timing breakdown of the last pf_apply() call (disk, convert, R wait, FUN, wall).
pf_last_stats <- function() .pf_env$last_stats


.report <- function(st, x) {
  cat(sprintf(paste0("[prefetchr] %d chunks, %.2f GB read in %.1f s wall | workers %d\n",
                     "            disk %.1f s, convert %.1f s (background) | R waited %.1f s | FUN %.1f s\n"),
              as.integer(st$chunks), st$bytes / 1e9, st$wall_seconds, as.integer(st$workers),
              st$io_seconds, st$convert_seconds, st$wait_seconds, st$fun_seconds))
}

#' Stream x through FUN and write the results (same rows, any columns) to a new .pfm.
pf_map <- function(x, FUN, path, ..., dtype = c("float32", "float64", "uint16"), range = c(0, 1), plan = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  FUN <- match.fun(FUN)
  dtype <- match.arg(dtype)
  first <- FUN(pfm_read(x, seq_len(min(x$nrow, 2))), ...)
  if (!is.matrix(first) || nrow(first) != min(x$nrow, 2)) stop("FUN must return a matrix with the same rows as its input")
  path <- file.path(normalizePath(dirname(path), mustWork = TRUE), basename(path))
  u16 <- .u16_scale(range)
  .Call(C_pf_create, path, as.double(ncol(first)), as.double(x$block_rows), .dtype_code(dtype), u16[["lo"]], u16[["scale"]])
  .Call(C_pf_set_nrow, path, x$nrow)
  writer <- function(m, ...) {
    r <- FUN(m, ...)
    storage.mode(r) <- "double"
    .Call(C_pf_write_rows, path, attr(m, "row_start") - 1, unname(r))
    NULL
  }
  pf_apply(x, writer, ..., plan = plan, combine = function(...) NULL, verbose = verbose)
  if (!is.null(x$dimnames[[1]]) || !is.null(colnames(first)))
    saveRDS(list(x$dimnames[[1]], colnames(first)), .sidecar(path))
  pfm_open(path)
}
