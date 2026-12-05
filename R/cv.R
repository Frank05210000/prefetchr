# Parallel nested cross-validation for methylation classifiers (top-K Welch t
# feature selection + elastic-net logistic regression), with the per-split work
# (imputation, covariate residualization, feature ranking) done once per split and
# shared by every K / C on the grid, and the outer folds run on all cores.

.auc <- function(y, p) {
  ok <- !is.na(p); y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (!n1 || !n0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Stratified, grouped k-fold: whole groups go to one fold; folds balanced for class counts.
.group_folds <- function(y, groups, k, seed) {
  set.seed(seed)
  g <- as.character(groups); ug <- unique(g)
  ug <- ug[sample.int(length(ug))]
  cnt <- t(vapply(ug, function(u) c(sum(y[g == u] == 0), sum(y[g == u] == 1)), numeric(2)))
  ord <- order(-rowSums(cnt))
  load <- matrix(0, k, 2); tot <- colSums(cnt); fold_of <- integer(length(ug))
  for (i in ord) {
    trial <- vapply(seq_len(k), function(f) {
      l <- load; l[f, ] <- l[f, ] + cnt[i, ]
      sum(apply(l / rep(pmax(tot, 1), each = k), 2, stats::sd)) + 1e-9 * sum(l[f, ])
    }, numeric(1))
    f <- which.min(trial); fold_of[i] <- f; load[f, ] <- load[f, ] + cnt[i, ]
  }
  fold <- fold_of[match(g, ug)]
  lapply(seq_len(k), function(f) list(train = which(fold != f), test = which(fold == f)))
}

.welch_abs <- function(Z, yy) {
  a <- Z[yy == 1, , drop = FALSE]; b <- Z[yy == 0, , drop = FALSE]
  na <- nrow(a); nb <- nrow(b)
  ma <- colMeans(a); mb <- colMeans(b)
  va <- (colSums(a * a) - na * ma^2) / (na - 1); vb <- (colSums(b * b) - nb * mb^2) / (nb - 1)
  t <- abs(ma - mb) / sqrt(pmax(va, 0) / na + pmax(vb, 0) / nb + 1e-12)
  t[!is.finite(t)] <- 0
  t
}

# Everything that depends only on the split (not on K or C): done once.
.prep_split <- function(X, y, cov, tr, te, residualize) {
  Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]
  med <- matrixStats::colMedians(Xtr, na.rm = TRUE); med[is.na(med)] <- 0
  if (anyNA(Xtr)) { i <- which(is.na(Xtr), arr.ind = TRUE); Xtr[i] <- med[i[, 2]] }
  if (anyNA(Xte)) { i <- which(is.na(Xte), arr.ind = TRUE); Xte[i] <- med[i[, 2]] }
  if (residualize) {
    A <- cbind(1, cov[tr, , drop = FALSE]); B <- qr.coef(qr(A), Xtr); B[is.na(B)] <- 0
    Xtr <- Xtr - A %*% B; Xte <- Xte - cbind(1, cov[te, , drop = FALSE]) %*% B
  }
  list(Xtr = Xtr, Xte = Xte, ytr = y[tr], rank = order(-.welch_abs(Xtr, y[tr])))
}

# Fit every C of one K in a single glmnet path; returns test probabilities (n_test x length(C)).
.fit_K <- function(sp, K, Cs, cov_tr, cov_te, alpha, add_cov) {
  sel <- if (is.null(K) || K >= ncol(sp$Xtr)) seq_len(ncol(sp$Xtr)) else sp$rank[seq_len(K)]
  Ztr <- sp$Xtr[, sel, drop = FALSE]; Zte <- sp$Xte[, sel, drop = FALSE]
  if (add_cov) { Ztr <- cbind(Ztr, cov_tr); Zte <- cbind(Zte, cov_te) }
  mu <- colMeans(Ztr); s <- matrixStats::colSds(Ztr); s[!is.finite(s) | s == 0] <- 1
  Ztr <- sweep(sweep(Ztr, 2, mu), 2, s, "/"); Zte <- sweep(sweep(Zte, 2, mu), 2, s, "/")
  yy <- sp$ytr; n <- length(yy)
  w <- ifelse(yy == 1, n / (2 * sum(yy == 1)), n / (2 * sum(yy == 0)))       # class_weight = "balanced"
  lam <- sort(1 / (Cs * n), decreasing = TRUE)                                 # sklearn C <-> glmnet lambda
  if (ncol(Ztr) == 1) { Ztr <- cbind(Ztr, 0); Zte <- cbind(Zte, 0) }
  ctl <- if ("control" %in% names(formals(glmnet::glmnet))) list(control = list(thresh = 1e-8, maxit = 1e6))
         else list(thresh = 1e-8, maxit = 1e6)                               # older glmnet
  fit <- do.call(glmnet::glmnet, c(list(Ztr, yy, family = "binomial", weights = w, alpha = alpha, lambda = lam,
                                        standardize = FALSE), ctl))
  p <- stats::predict(fit, Zte, s = lam, type = "response")
  p[, match(1 / (Cs * n), lam), drop = FALSE]
}

.grid_eval <- function(X, y, cov, tr, te, Ks, Cs, alpha, residualize, add_cov) {
  sp <- .prep_split(X, y, cov, tr, te, residualize)
  ct <- if (add_cov) cov[tr, , drop = FALSE] else NULL; ce <- if (add_cov) cov[te, , drop = FALSE] else NULL
  out <- lapply(Ks, function(K) .fit_K(sp, K, Cs, ct, ce, alpha, add_cov))
  out                                                      # list over K of (n_test x C) probabilities
}

.choose <- function(X, y, cov, groups, tr, Ks, Cs, alpha, residualize, add_cov, inner, seed) {
  if (length(Ks) * length(Cs) == 1) return(list(K = Ks[[1]], C = Cs[1]))
  folds <- .group_folds(y[tr], groups[tr], inner, seed)
  oof <- array(NA_real_, c(length(tr), length(Ks), length(Cs)))
  for (f in folds) {
    r <- .grid_eval(X, y, cov, tr[f$train], tr[f$test], Ks, Cs, alpha, residualize, add_cov)
    for (k in seq_along(Ks)) oof[f$test, k, ] <- r[[k]]
  }
  auc <- apply(oof, c(2, 3), function(p) .auc(y[tr], p))
  best <- which(auc == max(auc, na.rm = TRUE), arr.ind = TRUE)[1, ]   # first best, like a grid search
  list(K = Ks[[best[1]]], C = Cs[best[2]])
}

#' Parallel nested cross-validation of an elastic-net classifier on methylation data.
pf_nested_cv <- function(x, y, groups = NULL, covariates = NULL, K = c(20, 100, 500, 2000),
                         C = c(0.05, 0.5), alpha = 0.5, mode = c("methyl", "resid", "methyl+cov"),
                         outer = 5L, inner = 3L, repeats = 5L, seed = 42L, workers = NULL,
                         mem_fraction = 0.5, final = TRUE, verbose = TRUE) {
  if (!requireNamespace("glmnet", quietly = TRUE)) stop("pf_nested_cv needs the glmnet package")
  mode <- match.arg(mode)
  X <- t(as.matrix(x)); storage.mode(X) <- "double"         # samples x features
  y <- as.integer(if (is.factor(y)) y == levels(y)[2] else y)
  if (length(y) != nrow(X)) stop("length(y) must equal ncol(x) (samples are columns)")
  groups <- if (is.null(groups)) seq_along(y) else groups
  cov <- if (is.null(covariates)) NULL else { m <- as.matrix(covariates); storage.mode(m) <- "double"; m }
  if (mode != "methyl" && is.null(cov)) stop("mode '", mode, "' needs covariates")
  residualize <- mode == "resid"; add_cov <- mode == "methyl+cov"
  Ks <- as.list(K); if (!length(Ks)) Ks <- list(NULL)
  tasks <- expand.grid(fold = seq_len(outer), rep = seq_len(repeats))
  si <- pf_sysinfo()
  per_task <- 6 * 8 * prod(dim(X)) / 2^20 + 150                # MB: a few copies of the data per task
  W_mem <- max(1L, as.integer(floor(si$available_ram / 2^20 * mem_fraction / per_task)))
  W <- min(workers %||% si$logical_cores, W_mem, nrow(tasks))
  if (.Platform$OS.type == "windows") W <- 1L
  if (verbose) cat(sprintf("[pf_nested_cv] %d samples x %d features | %d repeats x %d outer folds = %d tasks, grid %d K x %d C | %d workers (memory allows %d)\n",
                           nrow(X), ncol(X), repeats, outer, nrow(tasks), length(Ks), length(C), W, W_mem))
  folds_by_rep <- lapply(seq_len(repeats), function(r) .group_folds(y, groups, outer, seed + r - 1L))
  t0 <- Sys.time()
  run <- function(i) {
    r <- tasks$rep[i]; f <- folds_by_rep[[r]][[tasks$fold[i]]]
    ch <- .choose(X, y, cov, groups, f$train, Ks, C, alpha, residualize, add_cov, inner, seed + r - 1L)
    p <- .grid_eval(X, y, cov, f$train, f$test, list(ch$K), ch$C, alpha, residualize, add_cov)[[1]][, 1]
    list(rep = r, test = f$test, p = p, K = if (is.null(ch$K)) NA else ch$K, C = ch$C)
  }
  res <- if (W > 1) parallel::mclapply(seq_len(nrow(tasks)), run, mc.cores = W, mc.preschedule = FALSE)
         else lapply(seq_len(nrow(tasks)), run)
  err <- vapply(res, inherits, logical(1), "try-error")
  if (any(err)) stop("a CV task failed: ", as.character(res[[which(err)[1]]]))
  oof <- matrix(NA_real_, length(y), repeats)
  for (r in res) oof[r$test, r$rep] <- r$p
  auc <- apply(oof, 2, function(p) .auc(y, p))
  chosen <- table(vapply(res, function(r) sprintf("K%s|C%s", r$K, r$C), ""))
  out <- list(auc = auc, mean_auc = mean(auc), sd_auc = stats::sd(auc), oof = oof,
              chosen = sort(chosen, decreasing = TRUE), workers = W)
  if (final) {
    full <- seq_along(y)
    ch <- .choose(X, y, cov, groups, full, Ks, C, alpha, residualize, add_cov, inner, seed)
    sp <- .prep_split(X, y, cov, full, full[1], residualize)
    sel <- if (is.null(ch$K) || ch$K >= ncol(X)) seq_len(ncol(X)) else sp$rank[seq_len(ch$K)]
    out$final <- list(K = ch$K, C = ch$C, features = colnames(X)[sel])
  }
  out$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  if (verbose) cat(sprintf("[pf_nested_cv] AUC %.3f +/- %.3f (%s) | %.1f min\n", out$mean_auc, out$sd_auc,
                           paste(sprintf("%.3f", auc), collapse = " "), out$minutes))
  out
}
