# pf_dmr: bumphunter (minfi's DMR finder) on a streamed .pfm file.
#
# Cost model of bumphunter: per-CpG coefficient for the observed design and B
# null designs, then region finding on the observed and on every null
# coefficient vector. Here every coefficient (observed + B null) is linear in
# the data row, coef = m %*% H, so ONE streamed pass with one BLAS product per
# chunk gives all of them; null regions are found for all B columns at once
# with vectorised run-length segmentation instead of B regionFinder() calls.

.bh_prec <- sqrt(.Machine$double.eps)            # bumphunter:::greaterOrEqual tolerance

# Hat columns: observed (column 1) and the B null designs (columns 2..B+1).
.dmr_hat <- function(design, coef, B, nullMethod, permutations, seed) {
  design <- as.matrix(design); n <- nrow(design)
  j <- if (is.character(coef)) match(coef, colnames(design)) else as.integer(coef)
  if (length(j) != 1 || is.na(j)) stop("coef must name one column of design")
  if (qr(design)$rank < ncol(design)) stop("design is not of full rank")
  v <- design[, j]; A <- design[, -j, drop = FALSE]
  qa <- qr(A); Qa <- qr.Q(qa)[, seq_len(qa$rank), drop = FALSE]
  S <- function(w) w - Qa %*% crossprod(Qa, w)            # residual-maker of the other columns
  sv <- as.vector(S(v)); h0 <- sv / sum(v * sv)             # = row j of (X'X)^-1 X' (Frisch-Waugh)
  if (B < 1) return(list(H = matrix(h0, n, 1), perms = NULL))
  if (nullMethod == "permutation") {
    if (is.null(permutations)) { set.seed(seed); permutations <- replicate(B, sample.int(n)) }
    permutations <- as.matrix(permutations)
    if (nrow(permutations) != n || ncol(permutations) != B) stop("permutations must be ncol(x) x B")
    vv <- matrix(v[permutations], n, B)                     # as bumphunter:::.getEstimate
    svv <- S(vv)
    Hn <- sweep(svv, 2, colSums(vv * svv), "/")
  } else {                                                  # bootstrap of scaled residuals
    if (is.null(permutations)) { set.seed(seed); permutations <- replicate(B, sample(seq_len(n), replace = TRUE)) }
    permutations <- as.matrix(permutations)
    if (nrow(permutations) != n || ncol(permutations) != B) stop("permutations must be ncol(x) x B")
    qx <- qr(design); Qx <- qr.Q(qx)
    h <- rowSums(Qx^2)
    # null beta_b = coef_j(resid[, idx_b] / sqrt(1 - h)); the null-model fit contributes 0
    # sample j of the bootstrap matrix enters with weight sum_{k: idx_k = j} h0[k]
    W <- vapply(seq_len(B), function(b) {
      r <- rowsum(h0, permutations[, b]); w <- numeric(n); w[as.integer(rownames(r))] <- r[, 1]; w
    }, numeric(n))
    W <- W / sqrt(1 - h)
    Hn <- W - Qx %*% crossprod(Qx, W)
  }
  list(H = cbind(h0, Hn), perms = permutations)
}

# Vectorised getSegments + per-segment summaries for every column of X.
# Returns a data.frame: col, dir, n (#CpGs), sum, idxStart, idxEnd, cluster.
.dmr_segments <- function(X, cluster, cutoff, ind) {
  if (length(cutoff) == 1) cutoff <- c(-cutoff, cutoff)
  cutoff <- sort(cutoff)
  ind <- sort(ind)
  o <- ind[order(cluster[ind])]                              # stable, as getSegments
  len <- length(o); k <- ncol(X)
  v <- as.vector(X[o, , drop = FALSE])
  col <- rep.int(seq_len(k), rep.int(len, k))
  cl <- rep.int(cluster[o], k)
  idx <- rep.int(o, k)
  keep <- !is.na(v)                                          # regionFinder drops NA per vector
  if (!all(keep)) { v <- v[keep]; col <- col[keep]; cl <- cl[keep]; idx <- idx[keep] }
  dir <- integer(length(v))
  dir[(v >= cutoff[2]) | (abs(v - cutoff[2]) <= .bh_prec)] <- 1L
  dir[v <= cutoff[1]] <- -1L
  m <- length(v)
  if (!m) return(data.frame(col = integer(), dir = integer(), n = integer(), sum = numeric(),
                            idxStart = integer(), idxEnd = integer(), cluster = integer()))
  brk <- c(TRUE, dir[-1] != dir[-m] | cl[-1] != cl[-m] | col[-1] != col[-m])
  seg <- cumsum(brk)
  sel <- dir != 0L
  seg <- seg[sel]; v <- v[sel]; col <- col[sel]; idx <- idx[sel]; dir <- dir[sel]; cl <- cl[sel]
  ms <- length(seg)
  if (!ms) return(data.frame(col = integer(), dir = integer(), n = integer(), sum = numeric(),
                             idxStart = integer(), idxEnd = integer(), cluster = integer()))
  st <- which(c(TRUE, seg[-1] != seg[-ms]))
  en <- c(st[-1] - 1L, ms)
  s <- rowsum(v, seg, reorder = FALSE)[, 1]
  data.frame(col = col[st], dir = dir[st], n = en - st + 1L, sum = unname(s),
             idxStart = idx[st], idxEnd = idx[en], cluster = cl[st])
}

# bumphunter::clusterMaker, vectorised
.dmr_cluster <- function(chr, pos, maxGap) {
  if (anyNA(chr) || anyNA(pos)) stop("NAs found in chr and/or pos")
  ch <- as.integer(factor(chr))                             # split() order = sorted factor levels
  o <- order(ch, pos)
  newc <- c(TRUE, ch[o][-1] != ch[o][-length(o)] | diff(pos[o]) > maxGap)
  id <- integer(length(o)); id[o] <- cumsum(newc)
  id
}

# Observed regions table in regionFinder's layout (fallback without bumphunter).
.dmr_table <- function(beta, chr, pos, cluster, cutoff, ind) {
  sg <- .dmr_segments(matrix(beta, ncol = 1), cluster, cutoff, ind)
  if (!nrow(sg)) return(data.frame())
  rng <- vapply(seq_len(nrow(sg)), function(i) {
    o <- sort(ind)[cluster[sort(ind)] == sg$cluster[i]]
    o <- o[o >= sg$idxStart[i] & o <= sg$idxEnd[i] & !is.na(beta[o])]
    range(pos[o]) }, numeric(2))
  cn <- table(cluster)
  tab <- data.frame(chr = as.character(chr[sg$idxStart]), start = rng[1, ], end = rng[2, ],
                    value = sg$sum / sg$n, area = abs(sg$sum), cluster = sg$cluster,
                    indexStart = sg$idxStart, indexEnd = sg$idxEnd, stringsAsFactors = FALSE)
  tab$L <- tab$indexEnd - tab$indexStart + 1
  tab$clusterL <- as.integer(cn[as.character(tab$cluster)])
  tab <- tab[order(-sg$dir, seq_len(nrow(tab))), ]          # up first, then down, as rbind(up, dn)
  tab[order(-tab$area), ]
}

#' Find differentially methylated regions: bumphunter::bumphunter, streamed.
#'
#' Same algorithm and output as bumphunter (Jaffe et al. 2012): per-CpG
#' coefficient of `coef`, clusters of CpGs closer than `maxGap`, candidate
#' regions where |coefficient| >= cutoff, and region p values / FWER from B
#' permutations (or residual bootstraps). The observed and all B null
#' coefficients come from one streamed pass (coefficients = M \%*\% H, one BLAS
#' product per chunk); null regions are found for all B at once, vectorised.
pf_dmr <- function(x, design, coef = 2L, chr, pos, cutoff = NULL, pickCutoffQ = 0.99, maxGap = 500,
                   smooth = FALSE, B = 100, nullMethod = c("permutation", "bootstrap"),
                   transform = c("M", "none"), seed = 1L, gpu = NULL, plan = NULL, verbose = FALSE,
                   permutations = NULL, clamp = 1e-4, smoothFunction = NULL, ...) {
  nullMethod <- match.arg(nullMethod)
  tc <- .transform_code(transform)
  if (is.character(x)) x <- pfm_open(x)
  inmem <- is.matrix(x)
  N <- if (inmem) nrow(x) else x$nrow
  n <- if (inmem) ncol(x) else x$ncol
  design <- as.matrix(design)
  if (nrow(design) != n) stop("design must have ncol(x) rows")
  if (length(pos) != N || length(chr) != N) stop("chr and pos must have nrow(x) elements")
  if (!is.null(permutations)) B <- ncol(as.matrix(permutations))
  B <- as.integer(B)
  if (is.null(cutoff) && B < 1) stop("cutoff = NULL picks the cutoff from the null; needs B >= 1")
  if (!is.null(cutoff) && !length(cutoff) %in% 1:2) stop("cutoff must have length 1 or 2")
  if (length(cutoff) == 2) cutoff <- sort(cutoff)
  if (isTRUE(gpu) && verbose) message("[pf_dmr] no GPU kernel for B+1 > 16 coefficients; using CPU BLAS")
  if (is.factor(chr)) chr <- as.character(chr)
  tm <- c(coef = 0, smooth = 0, regions = 0, null = 0)

  t0 <- proc.time()[[3]]
  hs <- .dmr_hat(design, coef, B, nullMethod, permutations, seed)
  H <- hs$H
  f <- function(m) {
    if (tc == 1L) { m <- pmin(pmax(m, clamp), 1 - clamp); m <- log2(m / (1 - m)) }
    m %*% H
  }
  CB <- if (inmem) f(x) else pf_apply(x, f, plan = plan, combine = rbind, verbose = verbose)
  dimnames(CB) <- NULL
  rawBeta <- CB[, 1]
  NullBeta <- if (B > 0) CB[, -1, drop = FALSE] else NULL
  rm(CB)
  tm["coef"] <- proc.time()[[3]] - t0

  bh <- requireNamespace("bumphunter", quietly = TRUE)
  cluster <- if (bh) bumphunter::clusterMaker(chr, pos, maxGap = maxGap) else .dmr_cluster(chr, pos, maxGap)

  t0 <- proc.time()[[3]]
  if (smooth) {
    if (!bh) stop("smooth = TRUE needs the bumphunter package")
    sf <- smoothFunction %||% bumphunter::locfitByCluster
    sm <- bumphunter::smoother(y = rawBeta, x = pos, cluster = cluster, weights = NULL,
                               smoothFunction = sf, verbose = FALSE, ...)
    Index <- which(sm$smoothed); beta <- as.vector(sm$fitted)
  } else { beta <- rawBeta; Index <- seq_len(N) }
  pvs <- NA
  if (B > 0) {
    ge <- (abs(NullBeta) >= abs(rawBeta)) | (abs(abs(NullBeta) - abs(rawBeta)) <= .bh_prec)
    pvs <- (rowSums(ge) + 1L) / (B + 1L); rm(ge)
    permBeta <- if (smooth) bumphunter::smoother(y = NullBeta, x = pos, cluster = cluster, weights = NULL,
                                                 smoothFunction = sf, verbose = FALSE, ...)$fitted else NullBeta
    if (is.null(cutoff)) cutoff <- stats::quantile(abs(permBeta), pickCutoffQ, na.rm = TRUE)
  }
  tm["smooth"] <- proc.time()[[3]] - t0
  if (verbose) message(sprintf("[pf_dmr] cutoff: %s", paste(round(cutoff, 3), collapse = ", ")))

  t0 <- proc.time()[[3]]
  tab <- if (bh) bumphunter::regionFinder(x = beta, chr = chr, pos = pos, cluster = cluster, cutoff = cutoff,
                                          ind = Index, verbose = FALSE)
         else .dmr_table(beta, chr, pos, cluster, cutoff, Index)
  tm["regions"] <- proc.time()[[3]] - t0
  out <- list(table = NA, coef = rawBeta, fitted = beta, pvaluesMarginal = pvs)
  if (nrow(tab) == 0) { if (verbose) message("[pf_dmr] No bumps found!"); return(out) }
  out$table <- tab
  if (B < 1) return(out)

  # ---- null regions for all B columns, in column batches (bounded memory) ----
  t0 <- proc.time()[[3]]
  per <- max(1L, floor(4e6 / N))
  segs <- lapply(split(seq_len(B), ceiling(seq_len(B) / per)), function(cols) {
    sg <- .dmr_segments(permBeta[, cols, drop = FALSE], cluster, cutoff, Index)
    sg$col <- cols[sg$col]; sg
  })
  sg <- do.call(rbind, segs); rm(segs)
  Ln <- sg$idxEnd - sg$idxStart + 1; Vn <- abs(sg$sum / sg$n); An <- abs(sg$sum); Pn <- sg$col
  ntot <- nrow(sg)
  Lo <- tab$L; Vo <- abs(tab$value); Ao <- tab$area
  # p.value: pooled null regions with L >= L_obs and |value| >= |value_obs|
  cnt1 <- numeric(nrow(tab))
  for (l in sort(unique(Ln))) {
    vs <- sort(Vn[Ln == l])
    hit <- Lo <= l
    if (any(hit)) cnt1[hit] <- cnt1[hit] + length(vs) - findInterval(Vo[hit] - .bh_prec, vs, left.open = TRUE)
  }
  # fwer: share of null sets with any such region -> per-permutation suffix max of |value| over L
  Lmax <- max(c(Ln, Lo, 1))
  MV <- matrix(-Inf, B, Lmax)
  if (ntot) { oo <- order(Vn); MV[cbind(Pn[oo], pmin(Ln[oo], Lmax))] <- Vn[oo] }
  MV <- MV[, Lmax:1, drop = FALSE]
  for (jj in seq_len(Lmax)[-1]) MV[, jj] <- pmax(MV[, jj], MV[, jj - 1])
  MV <- MV[, Lmax:1, drop = FALSE]
  fwer <- vapply(seq_along(Lo), function(i) mean(MV[, Lo[i]] >= Vo[i] - .bh_prec), 0)
  # area versions
  as <- sort(An)
  cnt2 <- length(as) - findInterval(Ao - .bh_prec, as, left.open = TRUE)
  MA <- rep(-Inf, B); if (ntot) { oo <- order(An); MA[Pn[oo]] <- An[oo] }
  fwerA <- vapply(Ao, function(a) mean(MA >= a - .bh_prec), 0)
  tm["null"] <- proc.time()[[3]] - t0

  tab$p.value <- cnt1 / ntot
  tab$fwer <- fwer
  tab$p.valueArea <- cnt2 / ntot
  tab$fwerArea <- fwerA
  tab <- tab[order(tab$fwer, -tab$area), ]
  out$table <- tab
  out$null <- list(nregions = tabulate(Pn, B))
  out$algorithm <- list(coef = coef, cutoff = cutoff, pickCutoffQ = pickCutoffQ, smooth = smooth,
                        maxGap = maxGap, nullMethod = nullMethod, B = B, permutations = hs$perms,
                        transform = match.arg(transform), seconds = tm)
  class(out) <- "bumps"
  out
}
