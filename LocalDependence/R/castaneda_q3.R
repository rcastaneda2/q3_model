#' Castaneda's Model-Building Approach to Q3
#'
#' Tests hypotheses about where local item dependence occurs by modeling Q3
#' values with a meta-regression (Castaneda, 2017). Each Q3 value is treated as an
#' effect size, and dummy-coded moderators identify the item pairs suspected of
#' local dependence. One model replaces a separate test for every item pair.
#'
#' @details
#' Q3 values are transformed with Fisher's r-to-z,
#' \eqn{z = \frac{1}{2}\log\frac{1 + Q_3}{1 - Q_3}}{z = 0.5 log((1 + Q3) / (1 - Q3))},
#' which has a sampling variance of approximately \eqn{1 / (N - 3)}. The model is
#' \deqn{z_i = \beta_0 + \beta_1 x_{1i} + \dots + \beta_p x_{pi} + u_i + e_i,}{z_i = b0 + b1 x1_i + ... + bp xp_i + u_i + e_i,}
#' where \eqn{u_i} has variance \eqn{\tau^2}{tau^2}. The intercept is the average
#' transformed Q3 of the pairs not flagged by any moderator, and is usually
#' slightly negative. With simple moderators, each slope is the difference
#' between the flagged pairs and that average, so a positive slope indicates
#' local dependence.
#'
#' \code{QM} tests all moderators jointly. With a single simple moderator it is
#' the test of local dependence. With \code{structure = "complex"} it also covers
#' the item indicators, so look at the z tests of the group moderators instead.
#' \code{QE} tests for residual heterogeneity. It is nearly always significant,
#' even without local dependence, because Q3 values that share an item are
#' related.
#'
#' Choose the moderators before looking at the Q3 values. The approach is
#' confirmatory, and picking the largest Q3 values as suspects invalidates the
#' p-values.
#'
#' The likelihood treats Q3 values as independent, which is an approximation. In
#' the simulations of Castaneda (2017), the random-effects model with simple
#' moderators had a Type I error rate close to .05 for item pairs, but the rate
#' was about .10 for clusters of items, and .11 for 10-item tests with large
#' samples. Interpret borderline results accordingly.
#'
#' @section Choice of estimator:
#' \code{"REML"} and \code{"DL"} fit the recommended random-effects model. They
#' give the same estimate when every pair has the same \code{N}.
#' \code{"FE"} fits a fixed-effect model (\eqn{\tau^2 = 0}{tau^2 = 0}). It had
#' inflated Type I error rates in the simulations, and should at least be combined
#' with \code{structure = "complex"}.
#'
#' @param q3_mat A symmetric matrix of Q3 values, for example from
#'   \code{\link{yens_q3}}, or from \code{residuals(fit, type = "Q3")} for a model
#'   fitted with \pkg{mirt}.
#' @param N The number of persons used to compute the Q3 values. If responses are
#'   missing, this can be a matrix with the number of persons for each item pair,
#'   as computed by \code{crossprod(!is.na(data))}.
#' @param moderator The item pairs suspected of local dependence. Either a list
#'   of item groups, or a numeric vector or matrix with one value or row per item
#'   pair in the order of \code{q3_mat[upper.tri(q3_mat)]}, such as the result of
#'   \code{\link{ld_moderators}}.
#' @param structure Passed to \code{\link{ld_moderators}} when \code{moderator} is
#'   a list; ignored otherwise.
#' @param method The estimator: \code{"REML"} (the default), \code{"DL"}
#'   (DerSimonian-Laird) or \code{"FE"} (fixed effect).
#' @return An object of class \code{"castaneda_q3"}, a list containing:
#' \item{beta, se, zval, pval}{Coefficients (on the Fisher z scale), standard
#'   errors, z statistics and two-sided p-values.}
#' \item{ci.lb, ci.ub}{Limits of the 95\% confidence intervals.}
#' \item{vcov}{Covariance matrix of the coefficients.}
#' \item{tau2}{Estimated between-pair variance.}
#' \item{QM, QM_df, QM_p}{Joint test of the moderators.}
#' \item{QE, QE_df, QE_p}{Test of residual heterogeneity.}
#' \item{k, method}{Number of item pairs used, and the estimator.}
#'
#' \code{print}, \code{coef} and \code{vcov} methods are available.
#' @references
#' Castaneda, R. (2017). \emph{A model-building approach to assessing Q3 values
#' for local item dependence} (Doctoral dissertation, University of California,
#' Merced). \url{https://escholarship.org/uc/item/8ng907hx}
#'
#' Viechtbauer, W. (2010). Conducting meta-analyses in R with the metafor
#' package. \emph{Journal of Statistical Software, 36}(3), 1-48.
#' \doi{10.18637/jss.v036.i03}
#' @seealso \code{\link{ld_moderators}}, \code{\link{yens_q3}}
#' @examples
#' # Simulate 10 items; items 1 to 3 measure a second, correlated trait
#' set.seed(1)
#' n <- 1000
#' a <- rep(1.7, 10)
#' b <- seq(-1.5, 1.5, length.out = 10)
#' theta <- rnorm(n)
#' second <- 0.5 * theta + sqrt(1 - 0.5^2) * rnorm(n)
#' trait <- cbind(matrix(second, n, 3), matrix(theta, n, 7))
#' p <- plogis(sweep(sweep(trait, 2, b), 2, a, "*"))
#' x <- 1 * (matrix(runif(length(p)), n) < p)
#'
#' # In practice, use item and person estimates from your IRT software
#' q3 <- yens_q3(x, theta, a, b)
#' castaneda_q3_model(q3, N = n, moderator = list(passage = 1:3))
#' @export
castaneda_q3_model <- function(q3_mat, N, moderator,
                               structure = c("simple", "complex"),
                               method = c("REML", "DL", "FE")) {
  structure <- match.arg(structure)
  method <- match.arg(method)

  q3_mat <- unclass(as.matrix(q3_mat))
  J <- ncol(q3_mat)
  if (!is.numeric(q3_mat) || nrow(q3_mat) != J || J < 3L) {
    stop("`q3_mat` must be a square numeric matrix for at least three items.",
         call. = FALSE)
  }
  ut <- upper.tri(q3_mat)
  q3 <- q3_mat[ut]
  if (!isTRUE(all.equal(q3, t(q3_mat)[ut]))) {
    stop("`q3_mat` must be symmetric.", call. = FALSE)
  }
  k <- length(q3)
  if (any(abs(q3) >= 1, na.rm = TRUE)) {
    stop("Q3 values must lie strictly between -1 and 1.", call. = FALSE)
  }

  if (is.numeric(N) && is.matrix(N) && all(dim(N) == J)) {
    n <- N[ut]
  } else if (is.numeric(N) && length(N) == 1L) {
    n <- rep(as.numeric(N), k)
  } else {
    stop("`N` must be a single number or an item-by-item matrix.", call. = FALSE)
  }

  if (is.list(moderator) && !is.data.frame(moderator)) {
    M <- ld_moderators(moderator, item_names(q3_mat), structure)
  } else {
    M <- as.matrix(moderator)
    if (is.logical(M)) storage.mode(M) <- "double"
    if (!is.numeric(M) || anyNA(M)) {
      stop("`moderator` must be numeric without missing values.", call. = FALSE)
    }
    if (nrow(M) != k) {
      stop(sprintf(paste(
        "`moderator` has %d values per variable but there are %d item pairs.",
        "To name suspect items instead, use a list such as list(LD = c(1, 2))."
      ), nrow(M), k), call. = FALSE)
    }
    if (is.null(colnames(M))) {
      colnames(M) <- if (ncol(M) == 1L) "moderator" else
        paste0("moderator", seq_len(ncol(M)))
    }
  }
  X <- cbind(intercept = 1, M)

  keep <- !is.na(q3)
  if (!all(keep)) {
    warning(sprintf("%d item pair(s) with missing Q3 values were dropped.",
                    sum(!keep)), call. = FALSE)
    X <- X[keep, , drop = FALSE]
    q3 <- q3[keep]
    n <- n[keep]
    k <- length(q3)
  }
  if (anyNA(n) || any(n <= 3)) {
    stop("`N` must be greater than 3 for every item pair.", call. = FALSE)
  }
  p <- ncol(X)
  if (k <= p) {
    stop("There are too few item pairs for this many moderators.", call. = FALSE)
  }
  if (qr(X)$rank < p) {
    stop("The moderators are redundant: one is constant or is a combination of the others.",
         call. = FALSE)
  }

  y <- atanh(q3)
  v <- 1 / (n - 3)
  fixed <- wls(y, X, 1 / v)
  QE <- sum((y - X %*% fixed$beta)^2 / v)
  tau2_dl <- max(0, (QE - (k - p)) / fixed$trP)
  tau2 <- switch(method,
    REML = reml_tau2(y, X, v, start = tau2_dl),
    DL = tau2_dl,
    FE = 0
  )
  fit <- wls(y, X, 1 / (v + tau2))

  beta <- drop(fit$beta)
  se <- sqrt(diag(fit$vcov))
  zval <- beta / se
  crit <- qnorm(0.975)
  QM <- sum(beta[-1L] * solve(fit$vcov[-1L, -1L, drop = FALSE], beta[-1L]))

  out <- list(
    beta = beta, se = se, zval = zval,
    pval = 2 * pnorm(abs(zval), lower.tail = FALSE),
    ci.lb = beta - crit * se, ci.ub = beta + crit * se,
    vcov = fit$vcov, tau2 = tau2,
    QM = QM, QM_df = p - 1L, QM_p = pchisq(QM, p - 1L, lower.tail = FALSE),
    QE = QE, QE_df = k - p, QE_p = pchisq(QE, k - p, lower.tail = FALSE),
    k = k, method = method
  )
  class(out) <- "castaneda_q3"
  out
}

# Weighted least squares with weights w = 1 / variance. Also returns the trace of
# P = W - WX(X'WX)^-1 X'W, without forming the k x k matrix.
wls <- function(y, X, w) {
  V <- solve(crossprod(X, w * X))
  dimnames(V) <- list(colnames(X), colnames(X))
  list(
    beta = V %*% crossprod(X, w * y),
    vcov = V,
    trP = sum(w) - sum(V * crossprod(X, w^2 * X))
  )
}

# REML estimate of tau^2 by Fisher scoring.
reml_tau2 <- function(y, X, v, start, tol = 1e-10, maxit = 200L) {
  tau2 <- start
  for (it in seq_len(maxit)) {
    w <- 1 / (v + tau2)
    fit <- wls(y, X, w)
    Py <- w * drop(y - X %*% fit$beta)
    VB <- fit$vcov %*% crossprod(X, w^2 * X)
    trPP <- sum(w^2) - 2 * sum(fit$vcov * crossprod(X, w^3 * X)) + sum(VB * t(VB))
    new <- max(0, tau2 + (sum(Py^2) - fit$trP) / trPP)
    if (abs(new - tau2) <= tol * (tau2 + mean(v))) return(new)
    tau2 <- new
  }
  warning("The REML estimate of tau^2 did not converge; consider method = \"DL\".",
          call. = FALSE)
  tau2
}

#' @export
coef.castaneda_q3 <- function(object, ...) object$beta

#' @export
vcov.castaneda_q3 <- function(object, ...) object$vcov

#' @export
print.castaneda_q3 <- function(x, digits = 4, ...) {
  q_line <- function(label, q, df, p) {
    cat(label, "(", df, ") = ", formatC(q, digits = 2, format = "f"), ", ",
        if (p < 1e-4) "p < .0001" else
          paste("p =", formatC(p, digits = 4, format = "f")),
        "\n", sep = "")
  }
  model <- if (x$method == "FE") "fixed-effect model" else
    paste0("random-effects model, ", x$method)
  cat("Model-building approach to Q3 (", x$k, " item pairs; ", model, ")\n\n", sep = "")
  printCoefmat(
    cbind(Estimate = x$beta, SE = x$se, `z value` = x$zval, `Pr(>|z|)` = x$pval),
    digits = digits, ...
  )
  cat("\n")
  q_line("Test of moderators:     QM", x$QM, x$QM_df, x$QM_p)
  q_line("Residual heterogeneity: QE", x$QE, x$QE_df, x$QE_p)
  cat("Between-pair variance:  tau^2 = ", format(x$tau2, digits = digits), "\n", sep = "")
  cat("Estimates are on the Fisher z scale.\n")
  invisible(x)
}
