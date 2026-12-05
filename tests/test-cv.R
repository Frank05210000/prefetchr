# pf_nested_cv: informative sites give a high AUC, noise gives ~0.5; folds keep groups intact
library(prefetchr)
if (requireNamespace("glmnet", quietly = TRUE)) {
  set.seed(1)
  n <- 120; p <- 400
  y <- rep(0:1, each = n / 2); chip <- rep(1:20, length.out = n)
  x <- matrix(rnorm(p * n), p, n, dimnames = list(paste0("cg", 1:p), NULL))
  x[1:10, y == 1] <- x[1:10, y == 1] + 1.2
  r <- pf_nested_cv(x, y, groups = chip, K = c(5, 50), C = c(0.05, 0.5), repeats = 2, workers = 2, verbose = FALSE)
  stopifnot(r$mean_auc > 0.85, all(r$final$features[1:3] %in% paste0("cg", 1:10)))
  r0 <- pf_nested_cv(x[11:p, ], y, groups = chip, K = 20, C = 0.5, repeats = 2, workers = 1, final = FALSE, verbose = FALSE)
  stopifnot(abs(r0$mean_auc - 0.5) < 0.2)
  f <- prefetchr:::.group_folds(y, chip, 5, 1)
  stopifnot(all(vapply(f, function(z) !length(intersect(chip[z$train], chip[z$test])), TRUE)))
  cov <- matrix(rnorm(n * 2), n)
  r2 <- pf_nested_cv(x, y, groups = chip, covariates = cov, mode = "resid", K = 10, C = 0.5, repeats = 1, workers = 1, final = FALSE, verbose = FALSE)
  stopifnot(r2$mean_auc > 0.8)
  cat("CV TESTS PASSED\n")
}
