`%||%` <- function(a, b) if (is.null(a)) b else a

.dtype_code <- function(dtype) c(float64 = 1L, float32 = 2L, uint16 = 3L)[[match.arg(dtype, c("float32", "float64", "uint16"))]]
.esize <- function(dtype) c(float64 = 8, float32 = 4, uint16 = 2)[[dtype]]
# uint16 = fixed point: value = lo + u * scale (u = 0..65534), 65535 = NA. Default range [0, 1]
# (beta values) gives a step of 1.5e-5, i.e. at most 7.6e-6 rounding error.
.u16_scale <- function(range) { stopifnot(length(range) == 2, range[2] > range[1]); c(lo = range[1], scale = diff(range) / 65534) }
.sidecar <- function(path) paste0(path, ".dimnames.rds")

#' Open a prefetchr matrix file (.pfm). Nothing is loaded into memory.
pfm_open <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  h <- .Call(C_pf_header, path)
  side <- .sidecar(path)
  structure(list(path = path, nrow = h$nrow, ncol = h$ncol, block_rows = h$block_rows,
                 dtype = c("float64", "float32", "uint16")[h$dtype], lo = h$lo, scale = h$scale,
                 dimnames = if (file.exists(side)) readRDS(side) else NULL),
            class = "pfm")
}

dim.pfm <- function(x) { d <- c(x$nrow, x$ncol); if (all(d < .Machine$integer.max)) as.integer(d) else d }
dimnames.pfm <- function(x) x$dimnames

print.pfm <- function(x, ...) {
  gb <- x$nrow * x$ncol * .esize(x$dtype)
  cat(sprintf("<pfm> %s x %s %s matrix on disk (%.2f GB; %.2f GB if loaded as double)\n",
              format(x$nrow, big.mark = ","), format(x$ncol, big.mark = ","), x$dtype,
              gb / 1e9, x$nrow * x$ncol * 8 / 1e9))
  cat(sprintf("  file: %s\n  block_rows: %s\n", x$path, format(x$block_rows, big.mark = ",")))
  if (x$dtype == "uint16") cat(sprintf("  uint16 range [%g, %g], step %.3g\n", x$lo, x$lo + 65534 * x$scale, x$scale))
  invisible(x)
}

#' Incremental writer: add row chunks of any size; memory holds at most one block.
pfm_writer <- function(path, ncol, block_rows = NULL, dtype = c("float32", "float64", "uint16"),
                       colnames = NULL, range = c(0, 1)) {
  dtype <- match.arg(dtype)
  u16 <- .u16_scale(range)
  # default: ~4 MB file blocks, so chunk size can be tuned finely even for wide matrices
  block_rows <- as.integer(block_rows %||% max(256, floor(4 * 2^20 / (ncol * .esize(dtype)) / 256) * 256))
  path <- file.path(normalizePath(dirname(path), mustWork = TRUE), basename(path))
  .Call(C_pf_create, path, as.double(ncol), as.double(block_rows), .dtype_code(dtype), u16[["lo"]], u16[["scale"]])
  if (file.exists(.sidecar(path))) unlink(.sidecar(path))
  st <- new.env(parent = emptyenv())
  st$buf <- NULL; st$written <- 0; st$clipped <- 0; st$rn <- list(); st$colnames <- colnames
  flush <- function(final = FALSE) {
    n <- if (is.null(st$buf)) 0L else nrow(st$buf)
    nw <- if (final) n else (n %/% block_rows) * block_rows
    if (nw > 0) {
      st$clipped <- st$clipped + .Call(C_pf_write_rows, path, st$written, st$buf[seq_len(nw), , drop = FALSE])
      st$written <- st$written + nw
      st$buf <- st$buf[-seq_len(nw), , drop = FALSE]
    }
  }
  add <- function(x) {
    x <- as.matrix(x)
    if (ncol(x) != ncol) stop("chunk has ", ncol(x), " columns, writer expects ", ncol)
    if (!is.double(x)) storage.mode(x) <- "double"
    if (is.null(st$colnames)) st$colnames <- colnames(x)
    st$rn[[length(st$rn) + 1L]] <- rownames(x) %||% rep(NA_character_, nrow(x))
    st$buf <- if (is.null(st$buf)) unname(x) else rbind(st$buf, unname(x))
    flush()
    invisible(NULL)
  }
  close <- function() {
    flush(final = TRUE)
    .Call(C_pf_set_nrow, path, st$written)
    if (st$clipped > 0) warning(sprintf("%s values outside range [%g, %g] were clipped (uint16 storage)",
                                        format(st$clipped, big.mark = ","), range[1], range[2]))
    rn <- unlist(st$rn, use.names = FALSE)
    if (all(is.na(rn))) rn <- NULL
    if (!is.null(rn) || !is.null(st$colnames)) saveRDS(list(rn, st$colnames), .sidecar(path))
    pfm_open(path)
  }
  list(add = add, close = close)
}

#' Write an in-memory matrix to a .pfm file.
pfm_write <- function(x, path, block_rows = NULL, dtype = c("float32", "float64", "uint16"), range = c(0, 1)) {
  x <- as.matrix(x)
  w <- pfm_writer(path, ncol(x), block_rows, match.arg(dtype), colnames(x), range)
  step <- max(1L, floor(64e6 / (8 * ncol(x))))
  for (s in seq(1, max(1, nrow(x)), by = step)) {
    w$add(x[s:min(nrow(x), s + step - 1), , drop = FALSE])
  }
  w$close()
}

#' Read rows (default: all) into memory, through the prefetch reader.
pfm_read <- function(x, rows = NULL) {
  if (is.character(x)) x <- pfm_open(x)
  if (is.null(rows)) {
    out <- pf_apply(x, function(m) m, plan = list(chunk_rows = .round_chunk(x, 2^26 / (8 * x$ncol)),
                    workers = 1L, depth = 2L, io_threads = 1L, nocache = FALSE), combine = rbind)
    return(out)
  }
  cr <- .round_chunk(x, 2^24 / (8 * x$ncol))
  ch <- sort(unique((rows - 1) %/% cr + 1))
  parts <- pf_apply(x, function(m) {
    r0 <- attr(m, "row_start"); keep <- sort(unique(rows[rows >= r0 & rows < r0 + nrow(m)]))
    m[keep - r0 + 1, , drop = FALSE]
  }, plan = list(chunk_rows = cr, workers = 1L, depth = 2L, io_threads = 1L, nocache = FALSE),
  chunks = ch, combine = rbind)
  parts[match(rows, sort(unique(rows))), , drop = FALSE]
}

#' Convert a large delimited text file (optionally .gz) to .pfm without loading it.
#' The first column holds row names; the remaining columns must be numeric.
pfm_import_text <- function(file, path, sep = ",", header = TRUE, chunk_lines = 50000L,
                            block_rows = NULL, dtype = c("float32", "float64", "uint16"), range = c(0, 1)) {
  con <- if (grepl("\\.gz$", file)) gzfile(file, "r") else file(file, "r")
  on.exit(close(con))
  cn <- NULL
  if (header) cn <- strsplit(gsub('"', "", readLines(con, n = 1L)), sep, fixed = TRUE)[[1]][-1]
  w <- NULL
  repeat {
    lines <- readLines(con, n = chunk_lines)
    if (!length(lines)) break
    d <- if (requireNamespace("data.table", quietly = TRUE)) {
      data.table::fread(text = lines, sep = sep, header = FALSE, data.table = FALSE, na.strings = c("", "NA"))
    } else {
      utils::read.table(text = lines, sep = sep, header = FALSE, quote = "\"", na.strings = c("", "NA"))
    }
    m <- as.matrix(d[, -1, drop = FALSE]); storage.mode(m) <- "double"
    rownames(m) <- as.character(d[[1]])
    if (is.null(w)) w <- pfm_writer(path, ncol(m), block_rows, match.arg(dtype), cn, range)
    w$add(m)
  }
  w$close()
}
