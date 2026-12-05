# uint16 fixed-point storage: round trip, NA, clipping, streaming, GPU kernels
library(prefetchr)
set.seed(4)
n <- 30; p <- 5000
b <- matrix(rbeta(p * n, 2, 3), p, n, dimnames = list(paste0("cg", 1:p), paste0("s", 1:n)))
b[3, 4] <- NA; b[10, 1] <- 0; b[11, 1] <- 1
f <- pfm_write(b, tempfile(fileext = ".pfm"), dtype = "uint16")
stopifnot(f$dtype == "uint16", file.size(f$path) == 4096 + 2 * p * n)
m <- pfm_read(f)
stopifnot(identical(is.na(m), is.na(b)), max(abs(m - b), na.rm = TRUE) <= 0.5 / 65534 + 1e-12,
          identical(dimnames(m), dimnames(b)), m[10, 1] == 0, m[11, 1] == 1)
r <- pf_apply(f, rowMeans, plan = list(chunk_rows = 1024, workers = 2L))
stopifnot(max(abs(r - rowMeans(m)), na.rm = TRUE) < 1e-12)
w <- tryCatch(pfm_write(b * 2, tempfile(fileext = ".pfm"), dtype = "uint16"), warning = function(w) conditionMessage(w))
stopifnot(is.character(w), grepl("clipped", w))
g <- pfm_write(b * 10 - 5, tempfile(fileext = ".pfm"), dtype = "uint16", range = c(-5, 5))
stopifnot(max(abs(pfm_read(g) - (b * 10 - 5)), na.rm = TRUE) <= 0.5 * 10 / 65534 + 1e-12)
if (isTRUE(pf_gpu_info()$available) && requireNamespace("limma", quietly = TRUE)) {
  d <- cbind(1, g = rep(0:1, length.out = n))
  f32 <- pfm_write(m, tempfile(fileext = ".pfm"), dtype = "float32")   # same values as the uint16 file
  a <- pf_gpu_lmfit(f, d, clamp = 1e-3); c32 <- pf_gpu_lmfit(f32, d, clamp = 1e-3)
  ok <- -3
  stopifnot(max(abs(a$coefficients - c32$coefficients)) < 1e-4, max(abs(a$sigma - c32$sigma)) < 1e-4)
  pa <- pf_gpu_permtest(f, d[, 2], B = 99); pc <- pf_gpu_permtest(f32, d[, 2], B = 99)
  stopifnot(identical(is.na(pa$t), is.na(pc$t)), max(abs(pa$t - pc$t), na.rm = TRUE) < 1e-3)
}
cat("UINT16 TESTS PASSED\n")
