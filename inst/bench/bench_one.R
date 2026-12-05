# Rscript bench_one.R <file.pfm> <workload: rowstats|limma> <config: inmem|naive|prefetch|auto>
suppressPackageStartupMessages({ library(prefetchr); library(matrixStats) })
a <- commandArgs(TRUE); f <- pfm_open(a[1]); wl <- a[2]; cfg <- a[3]
p <- f$ncol; set.seed(1)
grp <- rep(0:1, length.out = p); age <- rnorm(p, 60, 10); sex <- rep(0:1, each = 2, length.out = p)
X <- model.matrix(~ grp + age + sex)
FUN <- switch(wl,
  rowstats = function(m) {
    a <- m[, grp == 0, drop = FALSE]; b <- m[, grp == 1, drop = FALSE]
    v1 <- rowVars(a); v2 <- rowVars(b); se <- sqrt(v1 / ncol(a) + v2 / ncol(b))
    (rowMeans2(b) - rowMeans2(a)) / se
  },
  limma = function(m) {
    m <- log2(m / (1 - m))                      # beta -> M value
    limma::lmFit(m, X)$coefficients[, "grp"]
  })
t0 <- proc.time()[["elapsed"]]; tl <- NA; plan_s <- NA; w <- 1; cr <- NA
if (cfg == "inmem") {
  x <- pfm_read(f); tl <- proc.time()[["elapsed"]] - t0
  r <- FUN(x)
} else {
  plan <- switch(cfg,
    naive    = list(chunk_rows = 2^26 / (8 * p), workers = 1L, depth = 0L, nocache = TRUE),
    prefetch = list(chunk_rows = 2^26 / (8 * p), workers = 1L, depth = 2L, nocache = TRUE),
    auto     = { tp <- proc.time()[["elapsed"]]; pl <- pf_plan(f, FUN, verbose = TRUE); plan_s <- proc.time()[["elapsed"]] - tp; pl })
  w <- plan$workers; cr <- plan$chunk_rows
  r <- pf_apply(f, FUN, plan = plan); if (cfg != "auto") { w <- 1; cr <- prefetchr:::.round_chunk(f, plan$chunk_rows) }
}
el <- proc.time()[["elapsed"]] - t0
st <- if (cfg == "inmem") NULL else pf_last_stats()
cat(sprintf("RESULT,%s,%s,%s,%.2f,%s,%s,%d,%s,%.1f,%.1f,%.6f\n", basename(a[1]), wl, cfg, el,
            ifelse(is.na(tl), "", sprintf("%.2f", tl)), ifelse(is.na(plan_s), "", sprintf("%.2f", plan_s)), w,
            ifelse(is.na(cr), "", format(cr, scientific = FALSE)),
            if (is.null(st)) NA else st$wait_seconds, if (is.null(st)) NA else st$fun_seconds, sum(r, na.rm = TRUE)))
