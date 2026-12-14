# Responses to J items; items in `ld` load on a second trait that correlates
# `rho` with the first (the underlying LD design in Castaneda, 2017).
sim_binary <- function(n = 1000, J = 10, ld = 1:3, rho = 1) {
  a <- seq(1.2, 2, length.out = J)
  b <- rep_len(c(-1, 0.5, 0, 1, -0.5), J)
  theta <- rnorm(n)
  trait <- matrix(theta, n, J)
  trait[, ld] <- rho * theta + sqrt(1 - rho^2) * rnorm(n)
  p <- plogis(sweep(sweep(trait, 2, b), 2, a, "*"))
  x <- 1 * (matrix(runif(n * J), n) < p)
  colnames(x) <- paste0("i", seq_len(J))
  list(x = x, theta = theta, a = a, b = b)
}
