test_that("simple structure matches Table 2.2 of Castaneda (2017)", {
  m <- ld_moderators(c(1, 2, 3), 5)
  flagged <- rownames(m)[m[, 1] == 1]
  expect_setequal(flagged, c("Item1:Item2", "Item1:Item3", "Item2:Item3"))
  expect_equal(dim(m), c(10, 1))
})

test_that("complex structure matches Table 2.3 of Castaneda (2017)", {
  m <- ld_moderators(list(LD = 1:2), 5, "complex")
  expect_equal(colnames(m), c("LD", paste0("item_Item", 1:4)))
  expect_equal(unname(m["Item1:Item2", ]), c(1, 1, 1, 0, 0))
  expect_equal(unname(m["Item3:Item4", ]), c(0, 0, 0, 1, 1))
  expect_equal(unname(m["Item3:Item5", ]), c(0, 0, 0, 1, 0))
})

test_that("positions match the dissertation's IQ1 example", {
  expect_equal(which(ld_moderators(c(4, 12, 13), 25)[, 1] == 1), c(59, 70, 78),
               ignore_attr = TRUE)
  expect_equal(which(ld_moderators(c(11, 7, 5), 25)[, 1] == 1), c(20, 50, 52),
               ignore_attr = TRUE)
})

test_that("rows line up with the upper triangle of a matrix", {
  nm <- letters[1:6]
  lab <- outer(nm, nm, paste, sep = ":")
  m <- ld_moderators(list(g = c("b", "e")), nm)
  expect_identical(rownames(m), lab[upper.tri(lab)])
  expect_identical(rownames(m)[m[, "g"] == 1], "b:e")
})

test_that("invalid groups are rejected", {
  expect_error(ld_moderators(c(1, 6), 5), "not in the test")
  expect_error(ld_moderators("z", letters[1:3]), "not in the test")
  expect_error(ld_moderators(1, 5), "at least two")
  expect_error(ld_moderators(list(), 5), "at least one group")
  expect_error(ld_moderators(1:2, 1), "at least 2")
  expect_identical(colnames(ld_moderators(list(x = 1:2, 3:4), 5)), c("x", "LD2"))
})
