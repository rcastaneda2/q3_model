#' Castaneda's Model-Building Approach to Q3
#'
#' Evaluates Yen's Q3 values using a random-effects meta-analytic approach,
#' as proposed by Ruben Castaneda.
#'
#' @param model A fitted mirt model.
#' @param moderator A vector (or matrix) of dummy codes indicating the suspected local dependence structure.
#' @return An object of class `rma` from the `metafor` package.
#' @export
castaneda_q3_model <- function(model, moderator) {
  if (!requireNamespace("mirt", quietly = TRUE)) {
    stop("Package 'mirt' is required for this function.")
  }
  if (!requireNamespace("metafor", quietly = TRUE)) {
    stop("Package 'metafor' is required for this function.")
  }

  # Obtain Q3 residuals
  q3_mat <- mirt::residuals(model, type = "Q3")

  # Extract upper diagonal
  newq3 <- q3_mat[upper.tri(q3_mat, diag = FALSE)]
  newq3 <- as.vector(newq3)

  # Apply Fisher's r-to-z transformation
  q3_z <- 0.5 * log((1 + newq3) / (1 - newq3))

  # Compute conditional variance
  obs <- nrow(mirt::extract.mirt(model, "data"))
  if (is.null(obs) || obs <= 3) {
      stop("Not enough observations to compute variance (need N > 3).")
  }
  k <- length(q3_z)
  v <- rep(1 / (obs - 3), k)

  # Check if moderator length matches the number of Q3 effect sizes
  if (is.vector(moderator) && length(moderator) != k) {
      stop(sprintf("Length of moderator (%d) must match the number of Q3 pairs (%d)", length(moderator), k))
  } else if (is.matrix(moderator) && nrow(moderator) != k) {
      stop(sprintf("Number of rows in moderator matrix (%d) must match the number of Q3 pairs (%d)", nrow(moderator), k))
  }

  # Apply random-effects meta-analytic model
  ld <- metafor::rma(q3_z ~ moderator, v)

  return(ld)
}
