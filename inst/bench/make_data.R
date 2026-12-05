# Rscript make_data.R <out.pfm> <nrow> <ncol>   synthetic beta values, float32
library(prefetchr)
a <- commandArgs(TRUE); out <- a[1]; n <- as.numeric(a[2]); p <- as.integer(a[3])
set.seed(42)
w <- pfm_writer(out, p, dtype = "float32", colnames = sprintf("s%04d", seq_len(p)))
step <- max(1L, floor(2e8 / (8 * p)))
t0 <- Sys.time()
for (s in seq(1, n, by = step)) {
  k <- min(step, n - s + 1)
  mu <- runif(k, 0.05, 0.95)
  m <- mu + (matrix(runif(k * p), k, p) - 0.5) * 0.2
  m[m < 0.001] <- 0.001; m[m > 0.999] <- 0.999
  w$add(m)
}
f <- w$close(); print(f); cat("seconds", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
