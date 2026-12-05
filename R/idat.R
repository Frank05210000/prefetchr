# Memory-aware IDAT preprocessing (SeSAMe + optional BMIQ), the same steps as the
# project's analysis/preprocess_idat.R, but the number of parallel workers is chosen
# from a measured per-sample memory footprint so 16 GB machines do not swap.

.rss_mb <- function(pid = Sys.getpid())
  suppressWarnings(as.numeric(system(paste("ps -o rss= -p", pid), intern = TRUE))) / 1024

# One sample -> float32 file <tmp>/<i>.f32 (+ probe names once) ; returns a QC row (list).
.idat_one <- function(prefix, i, tmp, platform, steps, bmiq, seed, track = FALSE) {
  peak <- if (track) .rss_mb() else NA_real_
  tick <- function() if (track) peak <<- max(peak, .rss_mb())
  sdf <- sesame::readIDATpair(prefix); tick()
  pv <- sesame::pOOBAH(sdf, return.pval = TRUE); tick()
  frac_fail <- mean(pv > 0.05, na.rm = TRUE)
  sdf <- sesame::prepSesame(sdf, steps); tick()
  b <- sesame::getBetas(sdf)
  sex <- tryCatch(as.character(sesame::inferSex(b, platform = platform)), error = function(e) NA_character_)
  frac_na <- mean(is.na(b))
  nb <- rep(NA_real_, length(b)); names(nb) <- names(b)
  bmiq_ok <- NA
  if (bmiq) {
    design <- ifelse(sdf$col[match(names(b), sdf$Probe_ID)] == "2", 2L, 1L)
    ok <- !is.na(b) & !is.na(design)
    if (!is.null(seed)) set.seed(seed + i)          # BMIQ fits on a random subset of probes
    bm <- tryCatch(wateRmelon::BMIQ(pmin(pmax(b[ok], 1e-6), 1 - 1e-6), design[ok], plots = FALSE, pri = FALSE)$nbeta,
                   error = function(e) NULL)
    tick()
    bmiq_ok <- !is.null(bm)
    nb[ok] <- if (bmiq_ok) bm else b[ok]
  } else nb[] <- b
  pf <- file.path(tmp, "probes.txt")
  if (!file.exists(pf)) writeLines(names(nb), pf)
  con <- file(file.path(tmp, paste0(i, ".f32")), "wb"); writeBin(nb, con, size = 4); close(con)
  list(qc = data.frame(frac_fail = frac_fail, frac_na = frac_na, inferred_sex = sex, bmiq_ok = bmiq_ok,
                       n_probes = length(nb), error = NA_character_),
       peak_mb = peak)
}

#' Preprocess IDAT pairs into a .pfm file with memory-aware parallelism.
pf_preprocess_idat <- function(prefixes, path, platform = c("EPIC", "HM450"), sample_names = NULL,
                               steps = "QCDPB", bmiq = TRUE, seed = 1L, workers = NULL, mem_fraction = 0.5,
                               tmp = paste0(path, ".parts"), dtype = c("float32", "float64", "uint16"),
                               keep_parts = FALSE, verbose = TRUE) {
  for (p in c("sesame", if (bmiq) "wateRmelon"))
    if (!requireNamespace(p, quietly = TRUE)) stop("pf_preprocess_idat needs the ", p, " package")
  platform <- match.arg(platform); dtype <- match.arg(dtype)
  prefixes <- unname(as.character(prefixes)); n <- length(prefixes)
  if (is.null(sample_names)) sample_names <- basename(prefixes)
  stopifnot(length(sample_names) == n, !anyDuplicated(sample_names))
  dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
  qc_file <- function(i) file.path(tmp, paste0(i, ".qc.rds"))
  run_one <- function(i, track = FALSE) {
    r <- tryCatch(.idat_one(prefixes[i], i, tmp, platform, steps, bmiq, seed, track),
                  error = function(e) list(qc = data.frame(frac_fail = NA_real_, frac_na = NA_real_, inferred_sex = NA_character_,
                                                           bmiq_ok = FALSE, n_probes = NA_integer_, error = conditionMessage(e)),
                                           peak_mb = NA_real_))
    saveRDS(r$qc, qc_file(i))
    r
  }
  t0 <- Sys.time()
  todo <- which(!file.exists(qc_file(seq_len(n))))           # resumable
  peak_mb <- NA_real_
  if (length(todo)) {
    # pilot: one sample in this process, measuring the memory it adds
    suppressPackageStartupMessages({ loadNamespace("sesame"); if (bmiq) loadNamespace("wateRmelon") })
    invisible(gc())
    base <- .rss_mb()
    r1 <- run_one(todo[1], track = TRUE)
    t_one <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    per_worker <- max(256, r1$peak_mb - base) * 1.3              # 30% margin
    si <- pf_sysinfo()
    budget <- si$available_ram / 2^20 * mem_fraction
    W_mem <- max(1L, as.integer(floor(budget / per_worker)))
    W <- workers %||% min(si$logical_cores, W_mem)
    if (.Platform$OS.type == "windows") W <- 1L
    W <- max(1L, min(W, length(todo) - 1L))
    if (verbose)
      cat(sprintf("[pf_preprocess_idat] %d samples to do | pilot %.1f s, +%.0f MB per sample | RAM available %.1f GB, budget %.1f GB -> %d workers%s\n",
                  length(todo), t_one, r1$peak_mb - base, si$available_ram / 2^30, budget / 1024, W,
                  if (!is.null(workers) && workers > W_mem) sprintf(" (WARNING: memory suggests at most %d)", W_mem) else ""))
    rest <- todo[-1]
    if (length(rest)) {
      if (W > 1) parallel::mclapply(rest, run_one, mc.cores = W, mc.preschedule = FALSE)
      else lapply(rest, run_one)
    }
    peak_mb <- r1$peak_mb
  }
  # assemble column files into a row-block .pfm, one row band at a time
  qc <- do.call(rbind, lapply(seq_len(n), function(i) readRDS(qc_file(i))))
  qc <- cbind(sample = sample_names, prefix = prefixes, qc, stringsAsFactors = FALSE)
  good <- which(file.exists(file.path(tmp, paste0(seq_len(n), ".f32"))) & is.na(qc$error))
  if (!length(good)) stop("no sample was processed; see the error column of attr(result, 'qc')")
  probes <- readLines(file.path(tmp, "probes.txt"))
  np <- length(probes)
  bad_len <- good[file.size(file.path(tmp, paste0(good, ".f32"))) != 4 * np]
  if (length(bad_len)) stop("samples with a different probe set: ", paste(sample_names[bad_len], collapse = ", "))
  w <- pfm_writer(path, length(good), dtype = dtype, colnames = sample_names[good])
  band <- max(1L, as.integer(floor(64 * 2^20 / (8 * length(good)))))   # ~64 MB in memory
  cons <- lapply(good, function(i) file(file.path(tmp, paste0(i, ".f32")), "rb"))
  on.exit(lapply(cons, function(cn) try(close(cn), silent = TRUE)), add = TRUE)
  for (s in seq(1L, np, by = band)) {
    k <- min(band, np - s + 1L)
    m <- vapply(cons, function(cn) readBin(cn, "numeric", n = k, size = 4), numeric(k))
    if (k == 1L) m <- matrix(m, 1L)
    rownames(m) <- probes[s:(s + k - 1L)]
    w$add(m)
  }
  lapply(cons, close); on.exit()
  out <- w$close()
  utils::write.csv(qc, paste0(path, ".sampleqc.csv"), row.names = FALSE)
  if (!keep_parts) unlink(tmp, recursive = TRUE)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  .pf_env$last_stats <- list(minutes = mins, samples = length(good), failed = n - length(good), pilot_peak_mb = peak_mb)
  if (verbose) cat(sprintf("[pf_preprocess_idat] %d / %d samples, %d probes, %.1f min -> %s\n", length(good), n, np, mins, path))
  attr(out, "qc") <- qc
  out
}
