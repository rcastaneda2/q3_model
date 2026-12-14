test_that("expected counts integrate over the ability distribution", {
  set.seed(1)
  s <- sim_binary(800, 4)
  g <- c(0.2, 0, 0, 0.1)
  ld <- chen_thissen_ld(s$x, s$a, s$b, g)
  P <- function(j, t) g[j] + (1 - g[j]) * plogis(s$a[j] * (t - s$b[j]))
  p11 <- integrate(function(t) P(1, t) * P(2, t) * dnorm(t), -Inf, Inf)$value
  p1 <- integrate(function(t) P(1, t) * dnorm(t), -Inf, Inf)$value
  p2 <- integrate(function(t) P(2, t) * dnorm(t), -Inf, Inf)$value
  E <- 800 * c(1 - p1 - p2 + p11, p1 - p11, p2 - p11, p11)
  O <- as.vector(table(s$x[, 1], s$x[, 2]))
  expect_equal(ld$X2[1, 2], sum((O - E)^2 / E), tolerance = 1e-5)
  expect_equal(ld$G2[1, 2], 2 * sum(O * log(O / E)), tolerance = 1e-5)
  expect_equal(ld$X2_p[1, 2], pchisq(ld$X2[1, 2], 1, lower.tail = FALSE))
  expect_true(isSymmetric(ld$X2))
  expect_true(all(is.na(diag(ld$X2))))
})

test_that("expected counts use only persons who answered both items", {
  set.seed(2)
  s <- sim_binary(800, 4)
  x <- s$x
  x[1:400, 1] <- NA
  expect_equal(chen_thissen_ld(x, s$a, s$b)$X2[1, 2],
               chen_thissen_ld(s$x[-(1:400), ], s$a, s$b)$X2[1, 2])
})

test_that("empty cells and polytomous degrees of freedom are handled", {
  x <- cbind(c(0, 1, 2, 1, 0, 2), c(0, 1, 1, 1, 0, 1))
  ld <- chen_thissen_ld(x, c(1, 1), rbind(c(-1, 1), c(0, NA)))
  expect_equal(ld$df[1, 2], 2)
  expect_true(is.finite(ld$G2[1, 2]))
})

test_that("LD statistics match mirt", {
  skip_if_not_installed("mirt")
  set.seed(3)
  s <- sim_binary(800, 6)
  fit <- mirt::mirt(s$x, 1, "2PL", verbose = FALSE)
  par <- mirt::coef(fit, IRTpars = TRUE, simplify = TRUE)$items
  ld <- chen_thissen_ld(s$x, par[, "a"], par[, "b"])
  lower <- lower.tri(ld$X2)
  # mirt attaches a sign to the statistics and prints them below the diagonal
  X2 <- mirt::residuals(fit, type = "LD", verbose = FALSE)
  G2 <- mirt::residuals(fit, type = "LDG2", verbose = FALSE)
  expect_equal(ld$X2[lower], abs(X2[lower]), tolerance = 1e-3)
  expect_equal(ld$G2[lower], abs(G2[lower]), tolerance = 1e-3)
})
