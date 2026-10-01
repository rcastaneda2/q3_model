#' Chen & Thissen's LD Statistics
#'
#' Computes Chen & Thissen's LD statistics (LD-X2 and LD-G2) from scratch.
#'
#' @param data A matrix or data frame of dichotomous item responses (persons x items).
#' @param theta A vector of estimated person abilities.
#' @param a A vector of estimated item discriminations.
#' @param b A vector of estimated item difficulties.
#' @param c A vector of estimated item pseudo-guessing parameters (default is 0 for all items).
#' @return A list containing matrices for LD-X2 and LD-G2 statistics.
#' @export
chen_thissen_ld <- function(data, theta, a, b, c = rep(0, length(a))) {
  data <- as.matrix(data)
  N <- nrow(data)
  J <- ncol(data)

  P <- expected_probs(theta, a, b, c)
  Q <- 1 - P

  ld_x2 <- matrix(NA, J, J)
  ld_g2 <- matrix(NA, J, J)

  for (i in 1:(J - 1)) {
    for (j in (i + 1):J) {

      # Observed joint frequencies
      O_11 <- sum(data[, i] == 1 & data[, j] == 1, na.rm = TRUE)
      O_10 <- sum(data[, i] == 1 & data[, j] == 0, na.rm = TRUE)
      O_01 <- sum(data[, i] == 0 & data[, j] == 1, na.rm = TRUE)
      O_00 <- sum(data[, i] == 0 & data[, j] == 0, na.rm = TRUE)
      O <- c(O_11, O_10, O_01, O_00)

      # Expected joint frequencies (assuming local independence given theta)
      E_11 <- sum(P[, i] * P[, j], na.rm = TRUE)
      E_10 <- sum(P[, i] * Q[, j], na.rm = TRUE)
      E_01 <- sum(Q[, i] * P[, j], na.rm = TRUE)
      E_00 <- sum(Q[, i] * Q[, j], na.rm = TRUE)
      E <- c(E_11, E_10, E_01, E_00)

      # Pearson X2
      x2 <- sum(((O - E)^2) / E)

      # Likelihood Ratio G2
      # Add small constant to avoid log(0)
      O_safe <- ifelse(O == 0, 1e-10, O)
      g2 <- 2 * sum(O * log(O_safe / E))

      ld_x2[i, j] <- x2
      ld_x2[j, i] <- x2
      ld_g2[i, j] <- g2
      ld_g2[j, i] <- g2
    }
  }

  # Fill diagonals with NA
  diag(ld_x2) <- NA
  diag(ld_g2) <- NA

  return(list(X2 = ld_x2, G2 = ld_g2))
}
