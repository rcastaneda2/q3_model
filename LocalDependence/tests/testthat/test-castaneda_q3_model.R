make_q3 <- function(seed = 1, rho = 0.3, n = 1000) {
  set.seed(seed)
  s <- sim_binary(n, 10, 1:3, rho)
  yens_q3(s$x, s$theta, s$a, s$b)
}

test_that("estimates match metafor for every estimator", {
  skip_if_not_installed("metafor")
  q3 <- make_q3()
  set.seed(9)
  N <- matrix(0, 10, 10)
  N[upper.tri(N)] <- sample(100:1500, 45) # unequal N separates REML from DL
  N <- N + t(N)
  mods <- ld_moderators(list(g1 = 1:3, g2 = 6:8), colnames(q3))
  y <- atanh(q3[upper.tri(q3)])
  for (method in c("REML", "DL", "FE")) {
    fit <- castaneda_q3_model(q3, N, mods, method = method)
    ref <- metafor::rma(y, 1 / (N[upper.tri(N)] - 3), mods = mods, method = method,
                        control = list(threshold = 1e-10, maxiter = 1000))
    expect_equal(unname(fit$beta), as.vector(ref$beta), tolerance = 1e-6)
    expect_equal(unname(fit$se), ref$se, tolerance = 1e-6)
    expect_equal(unname(fit$pval), ref$pval, tolerance = 1e-5)
    expect_equal(unname(fit$ci.lb), ref$ci.lb, tolerance = 1e-6)
    expect_equal(fit$tau2, ref$tau2, tolerance = 1e-6)
    expect_equal(fit$QM, ref$QM, tolerance = 1e-6)
    expect_equal(fit$QE, ref$QE, tolerance = 1e-6)
    expect_equal(fit$QE_p, ref$QEp, tolerance = 1e-6)
  }
})

test_that("item groups, vectors and matrices give the same model", {
  q3 <- make_q3()
  by_index <- castaneda_q3_model(q3, 1000, list(LD = 1:3))
  by_name <- castaneda_q3_model(q3, 1000, list(LD = c("i1", "i2", "i3")))
  codes <- rep(0, 45)
  codes[1:3] <- 1
  by_code <- castaneda_q3_model(q3, 1000, codes)
  expect_equal(by_index, by_name)
  expect_equal(unname(coef(by_index)), unname(coef(by_code)))
  expect_equal(by_index$zval[["LD"]]^2, by_index$QM)
})

test_that("local dependence is detected only where it exists", {
  q3 <- make_q3(rho = 0.3)
  ld <- castaneda_q3_model(q3, 1000, list(1:3))
  expect_gt(coef(ld)[[2]], 0.1)
  expect_lt(ld$QM_p, 0.001)
  expect_gt(castaneda_q3_model(make_q3(rho = 1), 1000, list(1:3))$QM_p, 0.01)
})

test_that("the complex structure adds item indicators", {
  fit <- castaneda_q3_model(make_q3(), 1000, list(1:3), structure = "complex",
                            method = "FE")
  expect_equal(fit$QM_df, 10)
  expect_equal(fit$tau2, 0)
})

test_that("small p-values do not underflow to zero", {
  q3 <- matrix(0, 6, 6)
  q3[upper.tri(q3)] <- rep_len(c(-0.01, 0.01), 15)
  q3[1, 2] <- 0.2
  q3 <- q3 + t(q3)
  diag(q3) <- 1
  expect_gt(castaneda_q3_model(q3, 5000, list(1:2))$pval[[2]], 0)
})

test_that("blank or duplicated item names fall back to positions", {
  q3 <- make_q3()
  ref <- castaneda_q3_model(q3, 1000, list(1:3))
  colnames(q3) <- rep(c("x", ""), 5)
  expect_equal(castaneda_q3_model(q3, 1000, list(1:3)), ref)
})

test_that("missing Q3 values are dropped with a warning", {
  q3 <- make_q3()
  q3[4, 5] <- q3[5, 4] <- NA
  expect_warning(fit <- castaneda_q3_model(q3, 1000, list(1:3)), "1 item pair")
  expect_equal(fit$k, 44)
})

test_that("invalid input is rejected", {
  q3 <- make_q3()
  expect_error(castaneda_q3_model(q3, 3, list(1:3)), "greater than 3")
  expect_error(castaneda_q3_model(q3, 1000, c(1, 0)), "45 item pairs")
  expect_error(castaneda_q3_model(q3, 1000, rep(0, 45)), "redundant")
  expect_error(castaneda_q3_model(q3[, -1], 1000, list(1:3)), "square")
  q3[1, 2] <- 0.9
  expect_error(castaneda_q3_model(q3, 1000, list(1:3)), "symmetric")
})

test_that("print shows both Q tests", {
  fit <- castaneda_q3_model(make_q3(), 1000, list(passage = 1:3))
  expect_output(print(fit), "passage")
  expect_output(print(fit), "QM\\(1\\)")
  expect_output(print(fit), "QE\\(43\\)")
  expect_equal(sqrt(diag(vcov(fit))), fit$se)
})
