#' Castaneda's Model-Building Approach to Q3
#'
#' Evaluates Yen's Q3 values using a random-effects meta-analytic approach,
#' as proposed by Ruben Castaneda.
#'
#' @param q3_mat A square matrix of Q3 values.
#' @param N The number of examinees used to compute the Q3 values.
#' @param moderator A vector (or matrix) of dummy codes indicating the suspected local dependence structure.
#' @return A list containing the estimated intercept, moderator effect(s), Q statistics, and tau-squared.
#' @export
castaneda_q3_model <- function(q3_mat, N, moderator) {

  if (is.null(N) || N <= 3) {
      stop("Not enough observations to compute variance (need N > 3).")
  }

  # Extract upper diagonal
  newq3 <- q3_mat[upper.tri(q3_mat, diag = FALSE)]
  newq3 <- as.vector(newq3)

  # Apply Fisher's r-to-z transformation
  yi <- 0.5 * log((1 + newq3) / (1 - newq3))

  k <- length(yi)
  vi <- rep(1 / (N - 3), k)

  # Check if moderator length matches the number of Q3 effect sizes
  if (is.vector(moderator) && length(moderator) != k) {
      stop(sprintf("Length of moderator (%d) must match the number of Q3 pairs (%d)", length(moderator), k))
  } else if (is.matrix(moderator) && nrow(moderator) != k) {
      stop(sprintf("Number of rows in moderator matrix (%d) must match the number of Q3 pairs (%d)", nrow(moderator), k))
  }

  # Format predictor matrix X
  if (is.vector(moderator)) {
      X <- cbind(1, moderator)
  } else {
      X <- cbind(1, moderator)
  }

  # Compute DerSimonian-Laird estimator for tau^2
  W_fe <- diag(1 / vi)
  M <- solve(t(X) %*% W_fe %*% X)
  P <- W_fe - W_fe %*% X %*% M %*% t(X) %*% W_fe
  Q <- t(yi) %*% P %*% yi
  Q <- as.numeric(Q)
  df <- k - ncol(X)

  # DL estimator
  C <- sum(diag(P))
  tau2 <- max(0, (Q - df) / C)

  # Random effects weights
  W_re <- diag(1 / (vi + tau2))

  # Random effects estimates
  beta <- solve(t(X) %*% W_re %*% X) %*% t(X) %*% W_re %*% yi
  vb <- solve(t(X) %*% W_re %*% X)
  se <- sqrt(diag(vb))

  # Test statistics
  zval <- beta / se
  pval <- 2 * (1 - pnorm(abs(zval)))

  # Q-between (QM) for the moderators (testing all coefficients except intercept)
  if (ncol(X) > 1) {
      beta_mods <- beta[-1, , drop=FALSE]
      vb_mods <- vb[-1, -1, drop=FALSE]
      QM <- t(beta_mods) %*% solve(vb_mods) %*% beta_mods
      QM <- as.numeric(QM)
      QM_p <- 1 - pchisq(QM, df = ncol(X) - 1)
  } else {
      QM <- NA
      QM_p <- NA
  }

  res <- list(
      beta = beta,
      se = se,
      zval = zval,
      pval = pval,
      tau2 = tau2,
      QE = Q,
      QE_p = 1 - pchisq(Q, df = df),
      QM = QM,
      QM_p = QM_p
  )

  class(res) <- "castaneda_q3"
  return(res)
}
