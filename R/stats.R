#' Streaming two-group row statistics (Welch t-test, delta) for methylation matrices.
#' @param group factor/vector of length ncol(x) with two levels; second level vs first.
pf_rowstats <- function(x, group, plan = NULL, verbose = FALSE) {
  if (is.character(x)) x <- pfm_open(x)
  group <- factor(group)
  if (nlevels(group) != 2 || length(group) != x$ncol) stop("group must have 2 levels and length ncol(x)")
  g1 <- which(group == levels(group)[1]); g2 <- which(group == levels(group)[2])
  f <- function(m) {
    a <- m[, g1, drop = FALSE]; b <- m[, g2, drop = FALSE]
    cbind(n1 = matrixStats::rowSums2(!is.na(a)), n2 = matrixStats::rowSums2(!is.na(b)),
          mean1 = matrixStats::rowMeans2(a, na.rm = TRUE), mean2 = matrixStats::rowMeans2(b, na.rm = TRUE),
          var1 = matrixStats::rowVars(a, na.rm = TRUE), var2 = matrixStats::rowVars(b, na.rm = TRUE))
  }
  s <- pf_apply(x, f, plan = plan, combine = rbind, verbose = verbose)
  se2 <- s[, "var1"] / s[, "n1"] + s[, "var2"] / s[, "n2"]
  t <- (s[, "mean2"] - s[, "mean1"]) / sqrt(se2)
  df <- se2^2 / ((s[, "var1"] / s[, "n1"])^2 / (s[, "n1"] - 1) + (s[, "var2"] / s[, "n2"])^2 / (s[, "n2"] - 1))
  out <- data.frame(s, delta = s[, "mean2"] - s[, "mean1"], t = t, df = df,
                    p = 2 * pt(-abs(t), df), check.names = FALSE)
  rownames(out) <- x$dimnames[[1]]
  out
}

#' Streaming limma::lmFit. Returns an MArrayLM; run limma::eBayes() on it as usual.
#' Rows are independent in lmFit, so fitting chunk by chunk gives the same fit.
pf_lmfit <- function(x, design, transform = NULL, plan = NULL, verbose = FALSE, ...) {
  if (!requireNamespace("limma", quietly = TRUE)) stop("pf_lmfit needs the limma package")
  if (is.character(x)) x <- pfm_open(x)
  extra <- list(...)
  f <- function(m) {
    if (!is.null(transform)) m <- transform(m)
    fit <- do.call(limma::lmFit, c(list(m, design), extra))
    list(fit = fit)
  }
  parts <- pf_apply(x, f, plan = plan, combine = function(...) list(...), verbose = verbose)
  fits <- lapply(parts, `[[`, "fit")
  fit <- fits[[1]]
  rb <- function(field) {
    v <- lapply(fits, `[[`, field)
    if (is.null(v[[1]])) NULL else if (is.matrix(v[[1]])) do.call(rbind, v) else unlist(v, use.names = TRUE)
  }
  for (field in c("coefficients", "stdev.unscaled", "sigma", "df.residual", "Amean")) fit[[field]] <- rb(field)
  fit$genes <- NULL
  if (!is.null(x$dimnames[[1]])) rownames(fit$coefficients) <- rownames(fit$stdev.unscaled) <- x$dimnames[[1]]
  fit
}
