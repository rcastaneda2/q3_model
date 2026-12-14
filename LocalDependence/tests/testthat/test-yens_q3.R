test_that("Q3 is the correlation of residuals", {
  set.seed(1)
  s <- sim_binary(300, 5)
  g <- c(0.2, 0, 0.1, 0, 0)
  q3 <- yens_q3(s$x, s$theta, s$a, s$b, g)
  r <- sapply(1:5, function(j) {
    s$x[, j] - (g[j] + (1 - g[j]) / (1 + exp(-s$a[j] * (s$theta - s$b[j]))))
  })
  expect_equal(unname(q3), cor(r))
  expect_identical(colnames(q3), colnames(s$x))
  expect_equal(yens_q3(as.data.frame(s$x), s$theta, s$a, s$b, g), q3)
})

test_that("missing responses are handled pairwise", {
  set.seed(2)
  s <- sim_binary(300, 4)
  x <- s$x
  x[1:50, 1] <- NA
  q3 <- yens_q3(x, s$theta, s$a, s$b)
  expect_equal(q3[2, 3], yens_q3(s$x, s$theta, s$a, s$b)[2, 3])
  expect_equal(q3[1, 2], yens_q3(s$x[-(1:50), ], s$theta[-(1:50)], s$a, s$b)[1, 2])
})

test_that("graded response items use the expected score", {
  theta <- c(-1, 0, 0.5, 2)
  P <- LocalDependence:::category_probs(theta, 1.5, c(-1, 0.5, NA))
  expect_equal(rowSums(P), rep(1, 4))
  expect_equal(ncol(P), 3)
  up <- LocalDependence:::boundary_probs(theta, 1.5, c(-1, 0.5, NA))
  expect_equal(drop(P %*% 0:2), rowSums(up))
})

test_that("invalid input is rejected", {
  s <- sim_binary(50, 4)
  expect_error(yens_q3(s$x, s$theta[-1], s$a, s$b), "theta")
  expect_error(yens_q3(s$x, s$theta, s$a[-1], s$b), "same 4 items")
  expect_error(yens_q3(s$x + 1, s$theta, s$a, s$b), "above 1")
  expect_error(yens_q3(s$x / 2, s$theta, s$a, s$b), "whole numbers")
  expect_error(yens_q3(s$x, s$theta, s$a, s$b, rep(1, 4)), "\\[0, 1\\)")
  expect_error(yens_q3(s$x, s$theta, s$a, cbind(s$b, s$b - 1)), "increasing")
})

test_that("Q3 matches mirt for dichotomous and graded items", {
  skip_if_not_installed("mirt")
  set.seed(3)
  s <- sim_binary(600, 6)
  fit <- mirt::mirt(s$x, 1, "2PL", verbose = FALSE)
  par <- mirt::coef(fit, IRTpars = TRUE, simplify = TRUE)$items
  q3 <- yens_q3(s$x, mirt::fscores(fit)[, 1], par[, "a"], par[, "b"])
  ref <- mirt::residuals(fit, type = "Q3", verbose = FALSE)
  expect_equal(q3, unclass(ref), tolerance = 1e-6, ignore_attr = TRUE)

  d <- cbind(1.5, 0, -1.5)[rep(1, 5), ]
  g <- mirt::simdata(matrix(1.7, 5), d, 600, itemtype = "graded")
  fit <- mirt::mirt(g, 1, "graded", verbose = FALSE)
  par <- mirt::coef(fit, IRTpars = TRUE, simplify = TRUE)$items
  q3 <- yens_q3(g, mirt::fscores(fit)[, 1], par[, "a"], par[, c("b1", "b2", "b3")])
  ref <- mirt::residuals(fit, type = "Q3", verbose = FALSE)
  expect_equal(q3, unclass(ref), tolerance = 1e-6, ignore_attr = TRUE)
})
