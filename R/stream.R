.round_chunk <- function(x, rows) {
  br <- x$block_rows
  rows <- max(br, floor(rows / br) * br)
  if (rows >= x$nrow) rows <- max(br, ceiling(x$nrow / br) * br)
  as.double(rows)
}

#' Open a prefetching stream over row chunks of a .pfm file.
#' @param chunks 1-based chunk indices in the order they will be read (the read plan).
pf_stream <- function(x, chunk_rows = NULL, depth = 2L, io_threads = 1L, nocache = FALSE, chunks = NULL) {
  if (is.character(x)) x <- pfm_open(x)
  chunk_rows <- .round_chunk(x, chunk_rows %||% (2^25 / (8 * x$ncol)))
  nch <- ceiling(x$nrow / chunk_rows)
  chunks <- chunks %||% seq_len(nch)
  ptr <- .Call(C_pf_stream_open, x$path, chunk_rows, as.integer(depth), as.integer(io_threads),
               isTRUE(nocache), as.double(chunks) - 1)
  structure(list(ptr = ptr, pfm = x, chunk_rows = chunk_rows, chunks = chunks), class = "pf_stream")
}

#' Next chunk as a double matrix (NULL when done). Attributes: row_start, chunk.
pf_next <- function(s, dimnames = TRUE) {
  m <- .Call(C_pf_stream_next, s$ptr)
  if (is.null(m)) return(NULL)
  dn <- s$pfm$dimnames
  if (dimnames && !is.null(dn)) {
    r0 <- attr(m, "row_start")
    dimnames(m) <- list(if (!is.null(dn[[1]])) dn[[1]][r0:(r0 + nrow(m) - 1)], dn[[2]])
  }
  m
}

pf_close <- function(s) invisible(.Call(C_pf_stream_close, s$ptr))

pf_stream_stats <- function(s) .Call(C_pf_stream_stats, s$ptr)

pf_sysinfo <- function() .Call(C_pf_sysinfo_c)
