library(prefetchr)
set.seed(1)
td <- tempfile("pf"); dir.create(td)
ok <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg); cat("ok -", msg, "\n") }

# odd sizes: last block partial, chunk not dividing nrow
n <- 10007; p <- 13
x <- matrix(runif(n * p), n, p, dimnames = list(paste0("cg", seq_len(n)), paste0("s", seq_len(p))))
x[sample(length(x), 500)] <- NA

f64 <- pfm_write(x, file.path(td, "a64.pfm"), block_rows = 512, dtype = "float64")
ok(identical(dim(f64), dim(x)), "dim")
ok(identical(pfm_read(f64), x), "float64 round trip is exact (incl. NA and dimnames)")
f32 <- pfm_write(x, file.path(td, "a32.pfm"), block_rows = 1000, dtype = "float32")
y <- pfm_read(f32)
ok(identical(is.na(y), is.na(x)) && max(abs(y - x), na.rm = TRUE) < 1e-7, "float32 round trip within 1e-7")
ok(identical(pfm_read(f64, c(5, 3, 9999, 3)), x[c(5, 3, 9999, 3), ]), "row subset read")

rs <- rowSums(x, na.rm = TRUE)
for (w in c(1L, 3L)) for (cr in c(512, 1536, 20000)) for (d in c(1L, 2L, 4L)) {
  r <- pf_apply(f64, function(m) rowSums(m, na.rm = TRUE),
                plan = list(chunk_rows = cr, workers = w, depth = d, io_threads = min(d, 2L), nocache = d == 4L))
  ok(isTRUE(all.equal(as.vector(r), unname(rs))) && identical(names(r), names(rs)),
     sprintf("pf_apply rowSums workers=%d chunk=%d depth=%d", w, cr, d))
}

# read plan: custom chunk order
s <- pf_stream(f64, chunk_rows = 1024, chunks = c(3, 1, 10))
a <- pf_next(s); b <- pf_next(s); cc <- pf_next(s); z <- pf_next(s); pf_close(s)
ok(attr(a, "row_start") == 2049 && attr(b, "row_start") == 1 && nrow(cc) == n - 9216 && is.null(z),
   "stream follows the given read plan")

# incremental writer with uneven chunks
w <- pfm_writer(file.path(td, "w.pfm"), p, block_rows = 700, dtype = "float64")
i <- 1; while (i <= n) { k <- sample(1:3000, 1); w$add(x[i:min(n, i + k - 1), , drop = FALSE]); i <- i + k }
ok(identical(pfm_read(w$close()), x), "incremental writer, uneven chunks")

# pf_map
mv <- pf_map(f64, function(m) log2(m / (1 - m)), file.path(td, "m.pfm"), dtype = "float64",
             plan = list(chunk_rows = 1024, workers = 2L))
ok(isTRUE(all.equal(pfm_read(mv), log2(x / (1 - x)))), "pf_map writes transformed matrix")

# text import
csv <- file.path(td, "t.csv.gz"); con <- gzfile(csv, "w")
write.csv(x[1:3000, ], con, na = ""); close(con)
ti <- pfm_import_text(csv, file.path(td, "t.pfm"), chunk_lines = 777, block_rows = 256, dtype = "float64")
ok(isTRUE(all.equal(pfm_read(ti), x[1:3000, ])), "import gz csv in chunks")

# row stats vs t.test
g <- rep(c("ctl", "case"), length.out = p)
st <- pf_rowstats(f64, factor(g, c("ctl", "case")), plan = list(chunk_rows = 2048, workers = 2L))
for (k in c(1, 77, 5000)) {
  tt <- t.test(x[k, g == "case"], x[k, g == "ctl"])
  ok(abs(st$t[k] - tt$statistic) < 1e-10 && abs(st$p[k] - tt$p.value) < 1e-10, paste("Welch t row", k))
}

# lmFit + eBayes identical to in-memory limma
if (requireNamespace("limma", quietly = TRUE)) {
  X <- model.matrix(~ factor(g, c("ctl", "case")))
  e1 <- limma::eBayes(limma::lmFit(x, X))
  e2 <- limma::eBayes(pf_lmfit(f64, X, plan = list(chunk_rows = 1024, workers = 2L)))
  ok(max(abs(e1$t - e2$t), na.rm = TRUE) < 1e-10 && max(abs(e1$p.value - e2$p.value), na.rm = TRUE) < 1e-10,
     "pf_lmfit + eBayes == limma in memory")
}

pl <- pf_plan(f64, function(m) rowSums(m), verbose = FALSE)
ok(inherits(pl, "pf_plan") && pl$workers >= 1 && pl$chunk_rows %% 512 == 0, "pf_plan returns a valid plan")
ok(is.numeric(pf_sysinfo()$available_ram), "sysinfo")
unlink(td, recursive = TRUE)
cat("ALL TESTS PASSED\n")
