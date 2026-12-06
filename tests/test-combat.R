# pf_combat against sva::ComBat on an in-memory copy (skipped if sva is missing)
library(prefetchr)
if (!requireNamespace("sva", quietly = TRUE)) { cat("sva not installed: COMBAT TESTS SKIPPED\n"); quit("no") }
pf_combat <- prefetchr:::pf_combat
set.seed(3)
p <- 20000; n <- 60
batch <- rep(c("A", "B", "C"), times = c(18, 22, 20))
grp <- factor(rep(c("ctl", "case"), length.out = n))
mod <- model.matrix(~ grp)
bm <- c(A = 0, B = 0.05, C = -0.04)[batch]; bs <- c(A = 1, B = 1.5, C = 0.8)[batch]
mu <- rbeta(p, 2, 3)
b <- mu + sweep(matrix(rnorm(p * n, 0, 0.03), p, n), 2, bs, `*`)
b <- sweep(b, 2, bm, `+`) + outer(rnorm(p, 0, 0.02), as.numeric(grp == "case"))
b <- pmin(pmax(b, 0.001), 0.999)
dimnames(b) <- list(paste0("cg", 1:p), paste0("s", 1:n))
td <- tempfile("combat"); dir.create(td)
pl <- list(chunk_rows = 2048, workers = 2L)
svac <- function(...) { utils::capture.output(r <- suppressMessages(sva::ComBat(...))); r }
rel <- function(a, r) max(abs(a - r), na.rm = TRUE) / max(abs(r), na.rm = TRUE)

# 1. no missing values (sva's var.pooled = mean squared residual)
f64 <- pfm_write(b, file.path(td, "b64.pfm"), dtype = "float64", block_rows = 512)
ref <- svac(b, batch, mod)
out <- pf_combat(f64, batch, mod, path = file.path(td, "o1.pfm"), dtype = "float64", plan = pl)
d1 <- rel(pfm_read(out), ref); cat(sprintf("no NA, float64: max rel diff %.2e\n", d1))
stopifnot(d1 < 1e-8, identical(dimnames(pfm_read(out)), dimnames(b)))

# 2. NAs (sva switches to rowVars for var.pooled) + a row uniform within a batch
bn <- b
bn[cbind(sample(p, 40), sample(n, 40, TRUE))] <- NA
bn[11, batch == "B"] <- 0.5
fn <- pfm_write(bn, file.path(td, "bn.pfm"), dtype = "float64", block_rows = 512)
refn <- svac(bn, batch, mod)
outn <- pfm_read(pf_combat(fn, batch, mod, path = file.path(td, "o2.pfm"), dtype = "float64", plan = pl))
d2 <- rel(outn, refn); cat(sprintf("NA rows + uniform row, float64: max rel diff %.2e\n", d2))
stopifnot(d2 < 1e-8, identical(is.na(outn), is.na(refn)), isTRUE(all.equal(outn[11, ], bn[11, ])))

# 3. float32 storage of input and output
f32 <- pfm_write(b, file.path(td, "b32.pfm"), dtype = "float32")
ref32 <- svac(pfm_read(f32), batch, mod)
o32 <- pfm_read(pf_combat(f32, batch, mod, path = file.path(td, "o3.pfm"), plan = pl))
d3 <- rel(o32, ref32); cat(sprintf("float32: max rel diff %.2e\n", d3))
stopifnot(d3 < 1e-6)

# 4. reference batch, mean.only, M-value transform, no covariates
for (args in list(list(ref.batch = "B"), list(mean.only = TRUE))) {
  r <- do.call(svac, c(list(b, batch, mod), args))
  o <- pfm_read(do.call(pf_combat, c(list(f64, batch, mod, path = file.path(td, "o4.pfm"),
                                         dtype = "float64", plan = pl), args)))
  d <- rel(o, r); cat(sprintf("%s: max rel diff %.2e\n", names(args), d)); stopifnot(d < 1e-8)
}
M <- log2(b / (1 - b))
rM <- svac(M, batch, NULL)
oM <- pfm_read(pf_combat(f64, batch, path = file.path(td, "o5.pfm"), transform = "M", dtype = "float64", plan = pl))
dM <- rel(oM, 2^rM / (1 + 2^rM)); cat(sprintf("transform = 'M', no mod: max rel diff %.2e\n", dM)); stopifnot(dM < 1e-8)
cb <- attr(pf_combat(f64, batch, mod, path = file.path(td, "o6.pfm"), plan = list(chunk_rows = 4096, workers = 1L)), "combat")
stopifnot(cb$n.adjusted + cb$n.zero.var == p, cb$n.zero.var > 0, all(cb$iterations > 0))
unlink(td, recursive = TRUE)
cat("COMBAT TESTS PASSED\n")
