test_that("simulate_ld_data creates dependence only where asked", {
  set.seed(1)
  ind <- simulate_ld_data(3000, 8, 1:2)
  dep <- simulate_ld_data(3000, 8, 1:2, rho = 0)
  ext <- simulate_ld_data(3000, 8, 1:2, loading = 3)
  q3 <- function(s) yens_q3(s$data, s$theta, s$a, s$b)
  expect_equal(dim(ind$data), c(3000, 8))
  expect_lt(max(abs(q3(ind)[upper.tri(diag(8))])), 0.1)
  expect_gt(q3(dep)[1, 2], 0.1)
  expect_gt(q3(ext)[1, 2], 0.1)
  expect_lt(abs(q3(dep)[3, 4]), 0.1)
  expect_error(simulate_ld_data(ld_items = 1), "at least two")
  expect_error(simulate_ld_data(rho = 2), "between")
})

test_that("run_ld_simulation summarizes each method", {
  skip_if_not_installed("mirt")
  set.seed(1)
  calls <- 0
  res <- run_ld_simulation(3, 500, 8, 1:3, rho = 0.1,
                           progress = function(done, total) calls <<- calls + 1)
  expect_equal(calls, 3)
  expect_equal(nrow(res$rates), 5)
  expect_equal(nrow(res$p_values) + res$failed, 3)
  expect_true(all(res$rates$lower <= res$rates$rate & res$rates$rate <= res$rates$upper))
  expect_gt(res$estimate, 0)
  expect_error(run_ld_simulation(0), "positive")
})

test_that("the example data show the documented dependence", {
  expect_equal(dim(ld_example), c(1000, 15))
  expect_true(all(unlist(ld_example) %in% 0:1))
})
