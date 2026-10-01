#' Yen's Q3 Statistic
#'
#' Computes Yen's Q3 statistic for local item dependence from scratch.
#'
#' @param data A matrix or data frame of dichotomous item responses (persons x items).
#' @param theta A vector of estimated person abilities.
#' @param a A vector of estimated item discriminations.
#' @param b A vector of estimated item difficulties.
#' @param c A vector of estimated item pseudo-guessing parameters (default is 0 for all items).
#' @return A matrix of pairwise Q3 statistics (correlations of residuals).
#' @export
yens_q3 <- function(data, theta, a, b, c = rep(0, length(a))) {
  data <- as.matrix(data)

  # Compute expected probabilities using internal utility function
  P <- expected_probs(theta, a, b, c)

  # Compute residuals
  resids <- data - P

  # Compute Q3 (correlation matrix of residuals)
  # Uses pairwise.complete.obs to handle any missing data
  q3_mat <- cor(resids, use = "pairwise.complete.obs")

  return(q3_mat)
}
