library(prefetchr)
if (!isTRUE(pf_gpu_info()$available)) { cat("no GPU: skipped\n"); quit(save = "no") }
ok <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg); cat("ok -", msg, "\n") }
set.seed(2)
n <- 30011; p <- 60
mu <- runif(n, 0.05, 0.95)
x <- pmin(pmax(mu + matrix(rnorm(n * p, sd = 0.05), n, p), 0.001), 0.999)
grp <- rep(c("ctl", "case"), length.out = p)
x[1:200, grp == "case"] <- pmin(x[1:200, grp == "case"] + 0.15, 0.999)   # true differences
x[sample(n, 50), 3] <- NA                                                   # rows needing CPU refit
dimnames(x) <- list(paste0("cg", seq_len(n)), paste0("s", seq_len(p)))
f <- pfm_write(x, tempfile(fileext = ".pfm"), dtype = "float32", block_rows = 1024)
X <- model.matrix(~ factor(grp, c("ctl", "case")) + rnorm(p))
xf <- pfm_read(f)                                  # the float32 values the GPU sees
toM <- function(b) { b <- pmin(pmax(b, 1e-3), 1 - 1e-3); log2(b / (1 - b)) }

if (requireNamespace("limma", quietly = TRUE)) {
  e1 <- limma::eBayes(limma::lmFit(toM(xf), X))
  e2 <- limma::eBayes(pf_gpu_lmfit(f, X, chunk_mb = 2))   # small chunks: many chunks + last partial
  rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-3), na.rm = TRUE)
  cat(sprintf("  max abs diff: coef %.1e, t %.1e; max rel diff sigma %.1e; max |dp| %.1e\n",
              max(abs(e2$coefficients - e1$coefficients)), max(abs(e2$t - e1$t)), rel(e2$sigma, e1$sigma),
              max(abs(e2$p.value - e1$p.value))))
  ok(max(abs(e2$t - e1$t)) < 1e-2 && rel(e2$sigma, e1$sigma) < 1e-4 && max(abs(e2$p.value - e1$p.value)) < 1e-4,
     "GPU lmFit + eBayes matches limma (float32)")
  na <- which(is.na(rowSums(x)))
  ok(max(abs(e2$coefficients[na, ] - e1$coefficients[na, ])) < 1e-10, "NA rows refitted on CPU (exactly limma)")
  ok(identical(which(p.adjust(e1$p.value[, 2], "BH") < .05), which(p.adjust(e2$p.value[, 2], "BH") < .05)),
     "same FDR < 0.05 sites as limma")
}

g <- factor(grp, c("ctl", "case"))
c1 <- pf_permtest(f, g, B = 499, plan = list(chunk_rows = 4096, workers = 2L))
g1 <- pf_gpu_permtest(f, g, B = 499, chunk_mb = 2)
d <- abs(g1$count - c1$count)
cat(sprintf("  t max abs diff %.1e | counts identical %.4f, max count diff %d | NA rows %d vs %d\n",
            max(abs(g1$t - c1$t), na.rm = TRUE), mean(d == 0, na.rm = TRUE), max(d, na.rm = TRUE),
            sum(is.na(g1$p)), sum(is.na(c1$p))))
ok(max(abs(g1$t - c1$t), na.rm = TRUE) < 1e-3, "GPU permutation t matches CPU")
ok(mean(d == 0, na.rm = TRUE) > 0.999 && max(d, na.rm = TRUE) <= 2, "GPU permutation counts match CPU (float32 ties aside)")
ok(identical(is.na(g1$p), is.na(c1$p)), "NA rows handled the same")
cat("ALL GPU TESTS PASSED\n")
