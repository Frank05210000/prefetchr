# pf_permtest_lm: t equals lm(); counts equal a naive Freedman-Lane loop; GPU equals CPU
library(prefetchr)
set.seed(3)
n <- 36; p <- 3000
age <- rnorm(n, 60, 8); cell <- runif(n); sex <- rep(0:1, length.out = n); grp <- rep(0:1, each = n / 2)
d <- cbind(1, grp = grp, age = age, cell = cell, sex = sex)
M <- matrix(rnorm(p * n), p, n) + outer(rnorm(p), 0.03 * age) + outer(rnorm(p), 2 * cell)
M[1:100, grp == 1] <- M[1:100, grp == 1] + 0.8
M[5, 2] <- NA
b <- 1 / (1 + 2^-M)                                   # beta values whose M value is M
f64 <- pfm_write(b, tempfile(fileext = ".pfm"), dtype = "float64")
B <- 199
r <- pf_permtest_lm(f64, d, coef = "grp", B = B, transform = "M", clamp = 1e-12, gpu = FALSE,
                    plan = list(chunk_rows = 1024, workers = 2L))
tl <- apply(M[1:50, ], 1, function(yy) if (anyNA(yy)) NA else summary(lm(yy ~ d - 1))$coefficients["dgrp", "t value"])
stopifnot(max(abs(r$t[1:50] - tl), na.rm = TRUE) < 1e-8, is.na(r$t[5]))
# naive Freedman-Lane with the same permutations
set.seed(1); perms <- c(list(seq_len(n)), replicate(B, sample.int(n), simplify = FALSE))
Z <- d[, -2]
naive <- function(yy) {
  fz <- lm.fit(Z, yy); r0 <- fz$residuals; fit0 <- yy - r0
  ts <- vapply(perms, function(pm) { ys <- fit0 + r0[pm]; summary(lm(ys ~ d - 1))$coefficients["dgrp", "t value"] }, 0)
  sum(abs(ts[-1]) >= abs(ts[1]) * (1 - 1e-5))
}
cn <- vapply(c(1:4, 101:104), function(i) naive(M[i, ]), 0)
stopifnot(all(cn == r$count[c(1:4, 101:104)]))
if (isTRUE(pf_gpu_info()$available)) {
  f32 <- pfm_write(b, tempfile(fileext = ".pfm"), dtype = "float32")
  rc <- pf_permtest_lm(f32, d, coef = "grp", B = B, transform = "M", clamp = 1e-12, gpu = FALSE,
                       plan = list(chunk_rows = 1024, workers = 1L))
  rg <- pf_permtest_lm(f32, d, coef = "grp", B = B, transform = "M", clamp = 1e-12, gpu = TRUE, chunk_mb = 8)
  ok <- !is.na(rc$t)
  stopifnot(identical(ok, !is.na(rg$t)), max(abs(rg$t - rc$t)[ok]) < 1e-3,
            mean(rg$count[ok] == rc$count[ok]) > 0.99, max(abs(rg$count - rc$count)[ok]) <= 2)
}
cat("PERMTEST_LM TESTS PASSED\n")
