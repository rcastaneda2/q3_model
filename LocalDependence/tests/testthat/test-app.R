test_that("item groups are parsed from text", {
  items <- paste0("I", 1:5)
  expect_equal(LocalDependence:::parse_groups("a: I1, I3\n\n2 4 I5", items),
               setNames(list(c(1L, 3L), c(2L, 4L, 5L)), c("a", "")))
  expect_error(LocalDependence:::parse_groups("a: I1, I9", items), "I9")
  expect_error(LocalDependence:::parse_groups("a: 1, 9", items), "9")
  expect_error(LocalDependence:::parse_groups(" ", items), "at least one group")
})

test_that("analysis finds the dependent items in the example data", {
  skip_if_not_installed("mirt")
  res <- LocalDependence:::analyze_test(ld_example, "shared: I4, I12, I13")
  expect_lt(res$model$QM_p, 0.001)
  expect_match(LocalDependence:::describe_model(res$model),
               "shared: evidence of local dependence")
  expect_equal(nrow(res$pairs), 105)
  bad <- ld_example
  bad$I2 <- 1
  expect_error(LocalDependence:::analyze_test(bad, "a: 1, 3"), "I2")
})

test_that("mixed-format data can be analyzed", {
  skip_if_not_installed("mirt")
  set.seed(5)
  theta <- rnorm(800)
  answer <- function(b) rowSums(sapply(b, function(d) runif(800) < plogis(1.7 * (theta - d))))
  x <- cbind(answer(c(-1, 1)), answer(0), answer(c(-0.5, 0.5)), answer(0.5), answer(-0.5))
  fit <- LocalDependence:::fit_irt(LocalDependence:::check_responses(x))
  expect_equal(unname(rowSums(!is.na(fit$b))), c(2, 1, 2, 1, 1))
  expect_s3_class(LocalDependence:::analyze_test(x, "graded: 1, 3")$model, "castaneda_q3")
})

test_that("the app server runs both pages", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("mirt")
  expect_s3_class(run_ld_app(), "shiny.appobj")
  shiny::testServer(LocalDependence:::app_server, {
    session$setInputs(source = "example", groups = "shared: I4, I12, I13", analyze = 1)
    expect_match(output$q_tests, "1,000 persons, 105 item pairs")
    session$setInputs(groups = "x: I99, I1", analyze = 2)
    expect_error(output$q_tests, "I99")
    csv <- tempfile(fileext = ".csv")
    write.csv(ld_example[1:600, 1:8], csv, row.names = FALSE)
    session$setInputs(source = "upload", file = list(datapath = csv),
                      groups = "x: I1, I2", analyze = 3)
    expect_match(output$q_tests, "600 persons, 28 item pairs")
    session$setInputs(n = "500", items = 10, n_ld = 3, mechanism = "rho", rho = 1,
                      loading = 1, reps = 2, seed = 1, simulate = 1)
    expect_true(sim()$null)
    expect_match(output$rates, "Mantel-Haenszel")
  })
})
