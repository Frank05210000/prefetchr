# pf_rlm: vectorised IRLS equals per-row MASS::rlm + summary.rlm (huber and bisquare)
library(prefetchr)
library(MASS)
set.seed(11)
n <- 100; G <- 5000
grp <- rep(0:1, each = n / 2); age <- rnorm(n, 60, 8); cell <- runif(n); sex <- rep(0:1, length.out = n)
d <- cbind(Intercept = 1, grp = grp, age = age, cell = cell, sex = sex)
M <- matrix(rnorm(G * n), G, n) + outer(rnorm(G), 0.03 * age) + outer(rnorm(G), 2 * cell)
M[1:500, grp == 1] <- M[1:500, grp == 1] + 0.7
out <- matrix(runif(G * n) < 0.05, G, n)                 # 5% gross outliers
M[out] <- M[out] + sample(c(-1, 1), sum(out), TRUE) * runif(sum(out), 4, 10)
M[7, 3] <- NA; M[8, c(1, 60)] <- NA                      # NA rows -> MASS fallback
f <- pfm_write(M, tempfile(fileext = ".pfm"), dtype = "float64")

ref <- function(y, psi) {
  ok <- !is.na(y)
  fit <- suppressWarnings(if (psi == "huber") rlm(y[ok] ~ d[ok, ] - 1, psi = psi.huber, method = "M", scale.est = "MAD")
                          else rlm(y[ok] ~ d[ok, ] - 1, psi = psi.bisquare, method = "M", scale.est = "MAD"))
  cf <- summary(fit)$coefficients[2, ]
  c(cf, 2 * pt(-abs(cf[3]), sum(ok) - ncol(d)), fit$converged, length(fit$conv))
}
for (psi in c("huber", "bisquare")) {
  t0 <- proc.time()[["elapsed"]]
  r <- prefetchr:::pf_rlm(f, d, coef = "grp", psi = psi, plan = list(chunk_rows = 512, workers = 4L))
  tv <- proc.time()[["elapsed"]] - t0
  t0 <- proc.time()[["elapsed"]]
  R <- t(vapply(seq_len(G), function(i) ref(M[i, ], psi), numeric(6)))
  tm <- proc.time()[["elapsed"]] - t0
  ok <- R[, 5] == 1 & r$converged                          # both converged
  dif <- c(est = max(abs(r$estimate - R[, 1])[ok]), se = max(abs(r$se - R[, 2])[ok]),
           t = max(abs(r$t - R[, 3])[ok]), p = max(abs(r$p - R[, 4])[ok]))
  cat(sprintf("%-8s converged MASS %d / pf %d / agree %d of %d; iterations equal %.4f\n", psi,
              sum(R[, 5] == 1), sum(r$converged), sum(R[, 5] == r$converged), G, mean(R[, 6] == r$iterations)))
  print(signif(dif, 3))
  cat(sprintf("         pf_rlm %.2f s vs per-row MASS %.2f s\n", tv, tm))
  stopifnot(all(dif[1:3] < 1e-6), mean(R[, 5] == r$converged) > 0.999,
            abs(r$t[7] - R[7, 3]) < 1e-10, abs(r$t[8] - R[8, 3]) < 1e-10)
}
unlink(c(f$path, paste0(f$path, ".dimnames.rds")))
cat("RLM TESTS PASSED\n")
