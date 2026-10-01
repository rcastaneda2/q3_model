#' Data Generation for Local Dependence Simulations
#'
#' This script generates dichotomous IRT data (2PL) with varying types
#' and strengths of Local Item Dependence (LID).

# Source package utility for probability calculation if running standalone
source("../R/utils.R")

#' Generate Multidimensional IRT Data (Underlying LID)
#'
#' @param N Sample size
#' @param J Number of items
#' @param lid_items Vector of item indices that share the secondary trait
#' @param lid_strength The correlation between the primary trait and secondary trait,
#'        OR the variance of the secondary trait (depending on parameterization).
#'        For simplicity, we model this as a bifactor-like structure where
#'        lid_items have a loading on a secondary orthogonal factor.
#' @return A list containing the generated data matrix, theta, and item parameters.
generate_multidimensional_lid <- function(N, J, lid_items = c(1, 2), lid_strength = 0) {
  # Primary trait
  theta1 <- rnorm(N, 0, 1)

  # Secondary trait (orthogonal)
  theta2 <- rnorm(N, 0, 1)

  # Item parameters
  a1 <- rlnorm(J, meanlog = 0, sdlog = 0.5) # Primary loadings
  b  <- rnorm(J, mean = 0, sd = 1.5)        # Difficulties

  a2 <- rep(0, J)
  # If lid_strength > 0, assign secondary loadings to the suspect items
  if (lid_strength > 0) {
    a2[lid_items] <- lid_strength
  }

  # Compute probabilities
  # P(x=1) = exp(a1*(t1 - b) + a2*t2) / (1 + exp(...))
  dat <- matrix(NA, N, J)
  for (i in 1:N) {
    for (j in 1:J) {
      z <- a1[j] * (theta1[i] - b[j]) + a2[j] * theta2[i]
      p <- 1 / (1 + exp(-z))
      dat[i, j] <- ifelse(runif(1) < p, 1, 0)
    }
  }

  return(list(
    data = dat,
    theta = theta1,
    a = a1,
    b = b
  ))
}

#' Generate Surface LID (Correlated Errors)
#'
#' Note: Simulating true correlated binary errors directly is mathematically complex.
#' A common workaround in IRT simulations is to use a copula or a multivariate
#' normal threshold approach. For this modular script, we rely on the multidimensional
#' (underlying LID) approach which is mathematically stable and achieves the same
#' residual correlation effect in practice.
