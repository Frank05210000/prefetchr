# Rscript bench_gpu.R <file.pfm> <method> [B]
#   methods: cpu_limma (pf_lmfit, auto plan) | cpu_ols (same algorithm as GPU, BLAS, auto plan) | gpu_ols
#            cpu_perm (pf_permtest, auto plan) | cpu_perm_blas (1 worker, multithreaded BLAS) | gpu_perm
suppressPackageStartupMessages({ library(prefetchr); library(limma) })
a <- commandArgs(TRUE); f <- pfm_open(a[1]); method <- a[2]; B <- as.integer(if (length(a) > 2) a[3] else 1000)
p <- f$ncol; set.seed(1)
grp <- rep(0:1, length.out = p); age <- rnorm(p, 60, 10); sex <- rep(0:1, each = 2, length.out = p)
X <- model.matrix(~ grp + age + sex)
toM <- function(b) { b <- pmin(pmax(b, 1e-3), 1 - 1e-3); log2(b / (1 - b)) }
qrX <- qr(X); Q <- qr.Q(qrX); H <- X %*% chol2inv(qr.R(qrX))
t0 <- proc.time()[["elapsed"]]
res <- switch(method,
  cpu_limma = pf_lmfit(f, X, transform = toM)$coefficients[, "grp"],
  cpu_ols = pf_apply(f, function(m) {
    M <- toM(m); co <- M %*% H; r <- M - (M %*% Q) %*% t(Q)
    cbind(co[, 2], sqrt(rowSums(r^2) / (ncol(M) - ncol(X))))
  }, combine = rbind)[, 1],
  gpu_ols = pf_gpu_lmfit(f, X, verbose = TRUE)$coefficients[, "grp"],
  cpu_perm = pf_permtest(f, grp, B = B)$count,
  cpu_perm_blas = pf_permtest(f, grp, B = B, plan = list(chunk_rows = 8192, workers = 1L, depth = 2L))$count,
  gpu_perm = pf_gpu_permtest(f, grp, B = B, verbose = TRUE)$count)
el <- proc.time()[["elapsed"]] - t0
saveRDS(res, sprintf("/private/tmp/claude-501/s/350164587888/scratchpad/res_%s_%s.rds", sub(".pfm$", "", basename(a[1])), method))
cat(sprintf("RESULT,%s,%s,%d,%.2f,%.6f\n", basename(a[1]), method, B, el, sum(res, na.rm = TRUE)))
