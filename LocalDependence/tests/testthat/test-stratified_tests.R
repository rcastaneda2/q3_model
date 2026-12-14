test_that("Mantel-Haenszel and exact tests match the stats package", {
  set.seed(1)
  s <- sim_binary(300, 5)
  total <- rowSums(s$x)
  keep <- total > 0 & total < 5
  tab <- table(s$x[keep, 1], s$x[keep, 2], total[keep])
  for (alt in c("greater", "two.sided", "less")) {
    ref <- stats::mantelhaen.test(tab, correct = FALSE, alternative = alt)
    mh <- mantel_haenszel(s$x, alternative = alt)
    expect_equal(mh$p[1, 2], ref$p.value)
    ex <- stats::mantelhaen.test(tab, exact = TRUE, alternative = alt)
    expect_equal(fishers_exact(s$x, alternative = alt)[1, 2], ex$p.value)
  }
  expect_equal(mh$X2, mh$z^2)
})

test_that("a single stratum gives Fisher's exact test", {
  set.seed(2)
  s <- sim_binary(60, 3)
  p <- fishers_exact(s$x, strata = rep(1, 60), alternative = "two.sided")
  expect_equal(p[1, 2], stats::fisher.test(s$x[, 1], s$x[, 2])$p.value)
})

test_that("locally independent items are rarely flagged, dependent items are", {
  set.seed(3)
  null <- sim_binary(1000, 12)$x
  p <- mantel_haenszel(null)$p
  expect_lt(mean(p[upper.tri(p)] < 0.05), 0.05)
  ld <- sim_binary(1000, 12, 1:2, 0.2)$x
  expect_lt(mantel_haenszel(ld)$p[1, 2], 0.01)
  expect_lt(fishers_exact(ld[1:300, ])[1, 2], 0.05)
})

test_that("missing data and uninformative items do not cause errors", {
  set.seed(4)
  x <- sim_binary(200, 5)$x
  x[, 5] <- 1
  x[1:10, 1] <- NA
  mh <- mantel_haenszel(x)
  expect_true(is.na(mh$p[1, 5]))
  expect_equal(mh$p[1, 2], mantel_haenszel(x[-(1:10), ])$p[1, 2])
  expect_true(is.na(fishers_exact(x)[1, 5]))
  expect_error(mantel_haenszel(x + 1), "coded 0/1")
  expect_error(fishers_exact(x, strata = 1:3), "one value per row")
})
