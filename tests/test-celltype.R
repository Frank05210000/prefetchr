# pf_celltype against EpiDISH::epidish on an in-memory copy of the same matrix.
# Synthetic beta file: every reference CpG plus 200,000 random rows, 80 samples
# that are known mixtures of the reference profiles plus noise (~128 MB float64).
library(prefetchr)
if (!requireNamespace("EpiDISH", quietly = TRUE)) { cat("EpiDISH not installed, skipping\n"); quit("no") }
suppressPackageStartupMessages(library(EpiDISH))
pf_celltype <- prefetchr:::pf_celltype
data(centDHSbloodDMC.m); data(cent12CT.m)
set.seed(11)
nS <- 80; nRand <- 200000
ref <- centDHSbloodDMC.m
simulate <- function(ref) {
  Fm <- matrix(rgamma(ncol(ref) * nS, 2), ncol(ref)); Fm <- sweep(Fm, 2, colSums(Fm), "/")
  b <- ref %*% Fm + matrix(rnorm(nrow(ref) * nS, 0, 0.02), nrow(ref))
  list(b = pmin(pmax(b, 0.001), 0.999), F = t(Fm))
}
s1 <- simulate(ref)
s2 <- simulate(cent12CT.m[setdiff(rownames(cent12CT.m), rownames(ref)), ])
rnd <- matrix(runif(nRand * nS), nRand, dimnames = list(paste0("rnd", seq_len(nRand)), NULL))
beta <- rbind(s1$b, s2$b, rnd)
colnames(beta) <- paste0("S", seq_len(nS))
beta <- beta[sample(nrow(beta)), ]          # reference CpGs scattered through the file
beta[rownames(ref)[5], 3] <- NA              # one missing value
f <- pfm_write(beta, tempfile(fileext = ".pfm"), dtype = "float64")
cat(sprintf("file: %d x %d, %.0f MB\n", nrow(f), ncol(f), file.size(f$path) / 1e6))

near <- function(a, b, tol = 1e-6) max(abs(a - b)) < tol
pl <- list(workers = 4L)

# RPC (blood, 7 cell types)
r <- pf_celltype(f, "blood", "RPC", plan = pl, verbose = TRUE)
e <- epidish(beta, ref, method = "RPC")
stopifnot(r$n_cpg_used == nrow(ref), length(r$missing_cpg) == 0,
          identical(dimnames(r$estF), dimnames(e$estF)), near(r$estF, e$estF))
cat(sprintf("RPC  max |pf - EpiDISH| = %.2e, max |pf - truth| = %.3f\n", max(abs(r$estF - e$estF)), max(abs(r$estF - s1$F))))
stopifnot(max(abs(r$estF - s1$F)) < 0.05)
stopifnot(near(pf_celltype(f, "blood", "RPC", plan = list(workers = 1L))$estF, e$estF))

# CP, inequality and equality (EpiDISH's CP cannot take NA: compare on complete samples)
cc <- colSums(is.na(beta[rownames(ref), ])) == 0
for (con in c("inequality", "equality")) {
  r <- pf_celltype(f, "blood", "CP", constraint = con, plan = pl)
  e <- suppressMessages(epidish(beta[, cc], ref, method = "CP", constraint = con))
  stopifnot(near(r$estF[cc, ], e$estF))
  cat(sprintf("CP-%s max |pf - EpiDISH| = %.2e, max |pf - truth| = %.3f\n", con, max(abs(r$estF[cc, ] - e$estF)), max(abs(r$estF - s1$F))))
  stopifnot(max(abs(r$estF - s1$F)) < 0.05)
}

# CBS (only when e1071 is installed)
if (requireNamespace("e1071", quietly = TRUE)) {
  r <- pf_celltype(f, "blood", "CBS", plan = pl)
  e <- suppressMessages(epidish(beta[, cc], ref, method = "CBS"))
  stopifnot(near(r$estF[cc, ], e$estF), all(r$nu[cc] == e$nu))
  cat(sprintf("CBS  max |pf - EpiDISH| = %.2e\n", max(abs(r$estF[cc, ] - e$estF))))
}

# blood12 reference (cent12CT.m) and a user reference with CpGs missing from the file
r <- pf_celltype(f, "blood12", "RPC", plan = pl)
e <- epidish(beta, cent12CT.m, method = "RPC")
stopifnot(ncol(r$estF) == 12, near(r$estF, e$estF))
cat(sprintf("RPC blood12 max |pf - EpiDISH| = %.2e\n", max(abs(r$estF - e$estF))))
u <- rbind(ref[1:200, ], matrix(0.5, 3, 7, dimnames = list(paste0("cgMISSING", 1:3), colnames(ref))))
r <- pf_celltype(f$path, u, "RPC", plan = pl)
e <- epidish(beta, u, method = "RPC")
stopifnot(r$n_cpg_used == 200, identical(r$missing_cpg, paste0("cgMISSING", 1:3)), near(r$estF, e$estF))

unlink(c(f$path, paste0(f$path, ".dimnames.rds")))
cat("CELLTYPE TESTS PASSED\n")
