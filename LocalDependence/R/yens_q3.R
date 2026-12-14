#' Yen's Q3 Statistic
#'
#' Computes Yen's (1984) Q3 for every pair of items: the correlation, across
#' persons, between the items' residuals after removing the responses expected
#' under a unidimensional item response theory (IRT) model.
#'
#' @details
#' Item parameters use the traditional parameterization with no scaling
#' constant,
#' \deqn{P(X = 1 | \theta) = c + \frac{1 - c}{1 + \exp(-a(\theta - b))}.}{P(X = 1 | theta) = c + (1 - c) / (1 + exp(-a (theta - b))).}
#' Set every \code{a} to the same value for the Rasch or 1PL model, and leave
#' \code{c} at 0 for the 2PL model. If your parameters were estimated with the
#' constant 1.7, multiply \code{a} by 1.7 first.
#'
#' Polytomous items follow the graded response model. For these, supply
#' \code{b} as a matrix with one row per item and one column per threshold, and
#' code responses 0, 1, ..., up to the number of thresholds. Pad items that have
#' fewer thresholds with \code{NA} on the right. Dichotomous and polytomous items
#' can be mixed.
#'
#' Because \code{theta} is estimated from the same responses, Q3 values are
#' slightly negative on average even when items are locally independent.
#'
#' If you fitted the model with the \pkg{mirt} package,
#' \code{residuals(fit, type = "Q3")} returns the same matrix and can be passed
#' straight to \code{\link{castaneda_q3_model}}.
#'
#' @param data A matrix or data frame of item responses (persons in rows, items
#'   in columns), coded 0/1, or 0, 1, 2, ... for polytomous items. Missing values
#'   are removed pair by pair.
#' @param theta A numeric vector of estimated person abilities.
#' @param a A numeric vector of item discriminations.
#' @param b A numeric vector of item difficulties, or a matrix of thresholds
#'   (items in rows) for polytomous items.
#' @param c A numeric vector of lower asymptotes (pseudo-guessing parameters).
#'   Defaults to 0 for all items.
#' @return A symmetric matrix of Q3 values with ones on the diagonal.
#' @references
#' Yen, W. M. (1984). Effects of local item dependence on the fit and equating
#' performance of the three-parameter logistic model. \emph{Applied Psychological
#' Measurement, 8}(2), 125-145. \doi{10.1177/014662168400800201}
#' @seealso \code{\link{castaneda_q3_model}} to test hypotheses about Q3 values.
#' @examples
#' set.seed(1)
#' a <- rep(1.5, 6)
#' b <- seq(-1.5, 1.5, length.out = 6)
#' theta <- rnorm(500)
#' p <- plogis(sweep(outer(theta, b, "-"), 2, a, "*"))
#' x <- 1 * (matrix(runif(length(p)), nrow(p)) < p)
#' round(yens_q3(x, theta, a, b), 2)
#' @export
yens_q3 <- function(data, theta, a, b, c = rep(0, length(a))) {
  data <- check_responses(data)
  par <- check_items(data, a, b, c)
  if (!is.numeric(theta) || length(theta) != nrow(data)) {
    stop("`theta` must be numeric with one value per row of `data`.", call. = FALSE)
  }
  theta <- as.numeric(theta)

  expected <- vapply(seq_len(ncol(data)), function(j) {
    rowSums(boundary_probs(theta, par$a[j], par$b[j, ], par$c[j]))
  }, numeric(nrow(data)))

  cor(data - expected, use = "pairwise.complete.obs")
}
