#' Measure this machine and this workload, then choose how to stream.
#'
#' 1. Reads a few chunks straight from SSD (page cache bypassed) -> disk rows/s.
#' 2. Runs FUN on one chunk -> CPU rows/s per worker and FUN's temporary memory.
#' 3. Chooses workers (enough to keep every core busy, unless the disk is the
#'    limit), prefetch depth, chunk size (fits the memory budget, >= ~0.1 s of
#'    work, >= 4 tasks per worker for load balance) and page-cache policy.
#'
#' The read order is known in advance (the plan), so no guessing is needed:
#' each worker's background thread always reads exactly the next chunk.
pf_plan <- function(x, FUN = NULL, ..., mem_fraction = 0.5, max_workers = NULL,
                    pilot_mb = 32, target_mb = 32, verbose = TRUE) {
  if (is.character(x)) x <- pfm_open(x)
  si <- pf_sysinfo()
  cores <- max_workers %||% si$logical_cores %||% parallel::detectCores()
  budget <- mem_fraction * si$available_ram
  esz <- if (x$dtype == "float32") 4 else 8
  row_disk <- x$ncol * esz
  row_mem <- x$ncol * 8
  file_bytes <- x$nrow * row_disk

  # --- 1. disk throughput (cold reads) ---
  pilot_rows <- .round_chunk(x, pilot_mb * 2^20 / row_mem)
  nch <- ceiling(x$nrow / pilot_rows)
  pick <- unique(round(seq(1, nch, length.out = min(nch, 4))))
  s <- pf_stream(x, pilot_rows, depth = 1L, io_threads = 1L, nocache = TRUE, chunks = pick)
  m <- pf_next(s)
  while (!is.null(pf_next(s, dimnames = FALSE))) NULL
  st <- pf_stream_stats(s)
  pf_close(s)
  disk_Bps <- st$bytes / max(st$io_seconds, 1e-6)
  disk_rps <- disk_Bps / row_disk
  conv_rps <- st$bytes / row_disk / max(st$convert_seconds, 1e-6)  # background thread

  # --- 2. compute cost and temporary memory of FUN ---
  if (!is.null(FUN)) {
    FUN <- match.fun(FUN)
    g <- gc(reset = TRUE)
    vused <- g[2, 1]
    t1 <- system.time(FUN(m, ...))[["elapsed"]]
    g2 <- gc()
    vmax <- g2[2, which(colnames(g2) == "max used")[1]]
    t2 <- system.time(FUN(m, ...))[["elapsed"]]
    fun_s <- max(min(t1, t2), 1e-4)
    mem_factor <- max(0, (vmax - vused) * 8) / (nrow(m) * row_mem)
    cpu_rps <- nrow(m) / fun_s
  } else {
    cpu_rps <- Inf; mem_factor <- 1; fun_s <- 0
  }

  # --- 2b. parallel pilot: run FUN on k cores at once (as many as memory allows)
  # to measure real throughput under contention (P vs E cores, memory bandwidth).
  pilot_mem <- nrow(m) * row_mem * (2 + mem_factor)
  k <- as.integer(max(1, min(cores, floor(budget / pilot_mem))))
  par_rps <- cpu_rps * k
  if (!is.null(FUN) && k > 1 && is.finite(cpu_rps)) {
    tw <- system.time(parallel::mclapply(seq_len(k), function(i) { FUN(m, ...); NULL },
                                         mc.cores = k, mc.preschedule = FALSE))[["elapsed"]]
    par_rps <- k * nrow(m) / max(tw, 1e-4)
  }
  rm(m)
  eff <- if (is.finite(cpu_rps)) par_rps / (k * cpu_rps) else 1   # parallel efficiency per worker
  cpu_rps_at <- function(w) w * cpu_rps * min(1, eff)

  # --- 3. decisions ---
  supply_rps <- min(disk_rps, conv_rps)
  if (cpu_rps_at(cores) <= supply_rps) {
    workers <- cores; bottleneck <- "cpu"      # the SSD keeps every core busy
  } else {
    workers <- max(1L, min(cores, ceiling(supply_rps / cpu_rps_at(1) * 1.2))); bottleneck <- "disk"
    if (workers >= cores) bottleneck <- "cpu"
  }
  if (x$nrow / min(cpu_rps, supply_rps) < 1.5) { workers <- 1L; bottleneck <- "small" }
  depth <- if (bottleneck == "disk") 3L else 2L
  # memory per worker = depth slots (raw + double) + R copy + FUN temporaries
  per_row_at <- function(d) row_mem * (d * (1 + esz / 8) + 1 + mem_factor)
  min_rows <- min(x$block_rows, x$nrow)
  fit <- floor(budget / (min_rows * per_row_at(depth)))
  if (workers > fit && depth > 2) { depth <- 2L; fit <- floor(budget / (min_rows * per_row_at(depth))) }
  if (workers > fit) { workers <- max(1L, fit); bottleneck <- "memory" }
  workers <- as.integer(workers)
  per_row <- per_row_at(depth)
  rows_mem <- budget / (workers * per_row)
  # Small chunks keep memory for useful data: target ~32 MB per chunk, but at
  # least ~20 ms of FUN work (R call overhead) and at least 4 tasks per worker.
  rows_target <- target_mb * 2^20 / row_mem
  rows_min <- if (is.finite(cpu_rps)) 0.02 * cpu_rps else 0
  rows_lb <- x$nrow / (workers * 4)
  rows <- min(rows_mem, rows_lb, max(rows_target, rows_min))
  chunk_rows <- .round_chunk(x, rows)
  nocache <- file_bytes > 0.5 * si$available_ram
  rate <- min(cpu_rps_at(workers), supply_rps)
  plan <- structure(list(
    chunk_rows = chunk_rows, workers = workers, depth = depth, io_threads = 1L,
    nocache = nocache, tasks_per_worker = 4L, bottleneck = bottleneck,
    disk_MBps = disk_Bps / 1e6, cpu_rows_per_s = cpu_rps, parallel_efficiency = eff, fun_seconds_per_chunk = fun_s,
    mem_factor = mem_factor, memory_budget_GB = budget / 1e9,
    est_peak_GB = workers * chunk_rows * per_row / 1e9,
    est_seconds = x$nrow / rate, cores = cores), class = "pf_plan")
  if (verbose) print(plan)
  plan
}

print.pf_plan <- function(x, ...) {
  why <- switch(x$bottleneck,
                cpu = sprintf("CPU-bound: disk can feed more than %d workers -> all %d cores busy", x$cores, x$workers),
                disk = sprintf("disk-bound: %d workers already consume what the SSD delivers", x$workers),
                small = "small job: one worker (forking would cost more than it saves)",
                memory = sprintf("memory-bound: only %d workers fit the memory budget", x$workers))
  cat(sprintf(paste0("<pf_plan> %s\n",
                     "  workers %d | chunk_rows %s | prefetch depth %d | page cache %s\n",
                     "  measured: disk %.0f MB/s, FUN %.0f rows/s per worker (parallel efficiency %.0f%%), FUN temp memory x%.1f\n",
                     "  memory: est. peak %.2f GB of %.2f GB budget | est. time %.1f s\n"),
              why, x$workers, format(x$chunk_rows, big.mark = ","), x$depth,
              if (x$nocache) "bypassed" else "used",
              x$disk_MBps, x$cpu_rows_per_s, 100 * x$parallel_efficiency, x$mem_factor,
              x$est_peak_GB, x$memory_budget_GB, x$est_seconds))
  invisible(x)
}
