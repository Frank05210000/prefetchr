# pf_dmr: regions table and p values equal bumphunter::bumphunter with the same permutations
library(prefetchr)
pf_dmr <- prefetchr:::pf_dmr
ok_bh <- requireNamespace("bumphunter", quietly = TRUE)
ok_anno <- requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE)

# genuine 450K positions (first 50,000 probes, sorted), or a synthetic layout
if (ok_anno) {
  loc <- as.data.frame(getExportedValue("IlluminaHumanMethylation450kanno.ilmn12.hg19", "Locations"))[1:50000, ]
  loc <- loc[order(loc$chr, loc$pos), ]
  chr <- as.character(loc$chr); pos <- loc$pos
} else {
  chr <- rep(paste0("chr", 1:5), each = 10000); pos <- unlist(lapply(1:5, function(i) cumsum(rpois(10000, 300) + 1)))
}
N <- length(pos); n <- 40
set.seed(7)
grp <- rep(0:1, each = n / 2)
design <- cbind(1, grp = grp)
M <- matrix(rnorm(N * n, 0, 0.6), N, n) + rnorm(N, 0, 1.5)
cl <- bumphunter_cl <- if (ok_bh) bumphunter::clusterMaker(chr, pos, maxGap = 500) else prefetchr:::.dmr_cluster(chr, pos, 500)
stopifnot(identical(as.integer(cl), prefetchr:::.dmr_cluster(chr, pos, 500)))
big <- as.integer(names(which(table(cl) >= 6)))
planted <- sample(big, 20)
for (k in planted) {                                   # ~20 DMRs: 4-8 consecutive CpGs shifted by 1 M unit
  ii <- which(cl == k); ii <- ii[seq_len(min(length(ii), sample(4:8, 1)))]
  M[ii, grp == 1] <- M[ii, grp == 1] + sample(c(-1, 1), 1) * 1.2
}
M[123, 5] <- NA
f64 <- pfm_write(M, tempfile(fileext = ".pfm"), dtype = "float64")
B <- 30; cut <- 0.5
plan <- list(chunk_rows = 8192, workers = 2L)

r <- pf_dmr(f64, design, coef = 2, chr = chr, pos = pos, cutoff = cut, B = B, transform = "none",
            seed = 11, plan = plan)
# coefficients equal lm.fit
stopifnot(max(abs(r$coef[1:20] - apply(M[1:20, ], 1, function(y) lm.fit(design, y)$coefficients[2]))) < 1e-10)
# planted DMRs recovered
hit <- r$table$cluster[r$table$fwer <= 0.05]
cat(sprintf("planted clusters with fwer <= 0.05: %d / 20 (false: %d)\n", sum(planted %in% hit), sum(!hit %in% planted)))
stopifnot(sum(planted %in% hit) >= 18)

# fallback region finder (no bumphunter) gives the same table
tab2 <- prefetchr:::.dmr_table(r$fitted, chr, pos, cl, cut, seq_len(N))
o1 <- r$table[order(r$table$indexStart), ]; o2 <- tab2[order(tab2$indexStart), ]
stopifnot(nrow(o1) == nrow(o2), all(o1$start == o2$start), all(o1$end == o2$end), all(o1$L == o2$L),
          max(abs(o1$value - o2$value)) < 1e-12, max(abs(o1$area - o2$area)) < 1e-12)

if (ok_bh) {
  suppressPackageStartupMessages(library(bumphunter))
  cols <- c("chr", "start", "end", "value", "area", "cluster", "indexStart", "indexEnd", "L", "clusterL",
            "p.value", "fwer", "p.valueArea", "fwerArea")
  cmp <- function(a, b, what, tol = 1e-10) {
    a <- a[order(a$indexStart), cols]; b <- b[order(b$indexStart), cols]
    stopifnot(nrow(a) == nrow(b), identical(a$chr, b$chr), all(a$start == b$start), all(a$end == b$end),
              all(a$L == b$L), max(abs(a$value - b$value)) < tol, max(abs(a$area - b$area)) < tol)
    d <- max(abs(as.matrix(a[, cols[11:14]]) - as.matrix(b[, cols[11:14]])))
    cat(sprintf("%s: %d regions identical, max |p/fwer diff| = %.2g\n", what, nrow(a), d))
    stopifnot(d < 1e-12)
  }
  Mi <- M; set.seed(11)
  bh <- bumphunter(Mi, design, chr = chr, pos = pos, cutoff = cut, B = B, nullMethod = "permutation", verbose = FALSE)
  cmp(r$table, bh$table, "permutation")
  stopifnot(max(abs(r$pvaluesMarginal - bh$pvaluesMarginal), na.rm = TRUE) < 1e-12)

  # cutoff picked from the null (pickCutoff = TRUE)
  rp <- pf_dmr(f64, design, chr = chr, pos = pos, cutoff = NULL, pickCutoffQ = 0.995, B = B, transform = "none",
               seed = 11, plan = plan)
  set.seed(11)
  bp <- bumphunter(Mi, design, chr = chr, pos = pos, pickCutoff = TRUE, pickCutoffQ = 0.995, B = B, verbose = FALSE)
  stopifnot(abs(rp$algorithm$cutoff - bp$algorithm$cutoff) < 1e-12)
  cmp(rp$table, bp$table, "pickCutoff")

  # bootstrap null with a covariate
  age <- rnorm(n, 50, 10); d3 <- cbind(design, age = age)
  rb <- pf_dmr(f64, d3, chr = chr, pos = pos, cutoff = cut, B = 20, nullMethod = "bootstrap", transform = "none",
               seed = 5, plan = plan)
  set.seed(5)
  bb <- suppressMessages(bumphunter(Mi, d3, chr = chr, pos = pos, cutoff = cut, B = 20, nullMethod = "bootstrap",
                                    verbose = FALSE))
  cmp(rb$table, bb$table, "bootstrap")

  # beta input with transform = "M" (float32 file) vs bumphunter on the M values
  b <- 1 / (1 + 2^-M)
  f32 <- pfm_write(b, tempfile(fileext = ".pfm"), dtype = "float32")
  rm32 <- pf_dmr(f32, design, chr = chr, pos = pos, cutoff = cut, B = B, transform = "M", clamp = 1e-12,
                 seed = 11, plan = plan)
  stopifnot(max(abs(rm32$coef - bh$coef), na.rm = TRUE) < 1e-3)
  a <- rm32$table; bt <- bh$table
  key <- function(t) paste(t$chr, t$start, t$end)
  cat(sprintf("float32 + M transform: %d of %d regions identical\n", sum(key(a) %in% key(bt)), nrow(bt)))
  stopifnot(mean(key(bt) %in% key(a)) > 0.98)

  # smoothing (loess within clusters) on a subset
  s <- 1:5000
  fs <- pfm_write(M[s, ], tempfile(fileext = ".pfm"), dtype = "float64")
  # bumphunter draws its permutations AFTER smoothing the observed coefficients (the smoother's %dorng%
  # consumes random numbers), so replay that RNG stream to give pf_dmr the same permutations
  set.seed(3)
  invisible(smoother(y = as.vector(M[s, ] %*% prefetchr:::.dmr_hat(design, 2, 0, "permutation", NULL, 1)$H),
                     x = pos[s], cluster = clusterMaker(chr[s], pos[s], maxGap = 500),
                     smoothFunction = loessByCluster, verbose = FALSE))
  perms <- replicate(10, sample.int(n))
  rs <- pf_dmr(fs, design, chr = chr[s], pos = pos[s], cutoff = 0.3, permutations = perms, smooth = TRUE,
               transform = "none", plan = list(chunk_rows = 1024, workers = 1L), smoothFunction = loessByCluster)
  set.seed(3)
  bs <- bumphunter(M[s, ], design, chr = chr[s], pos = pos[s], cutoff = 0.3, B = 10, smooth = TRUE,
                   smoothFunction = loessByCluster, verbose = FALSE)
  cmp(rs$table, bs$table, "smooth (loess)", tol = 1e-8)   # loess refits differ by ~1e-11
  unlink(c(f32$path, fs$path))
}
unlink(f64$path)
cat("DMR TESTS PASSED\n")
