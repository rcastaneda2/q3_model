#' Compute expected IRT probabilities (3PL)
#'
#' @param theta A vector of person abilities.
#' @param a A vector of item discriminations.
#' @param b A vector of item difficulties.
#' @param c A vector of item pseudo-guessing parameters.
#' @return A matrix of expected probabilities (persons x items).
#' @keywords internal
expected_probs <- function(theta, a, b, c = rep(0, length(a))) {
  N <- length(theta)
  J <- length(a)
  P <- matrix(0, nrow = N, ncol = J)

  for (j in 1:J) {
    z <- a[j] * (theta - b[j])
    P[, j] <- c[j] + (1 - c[j]) / (1 + exp(-z))
  }

  return(P)
}
