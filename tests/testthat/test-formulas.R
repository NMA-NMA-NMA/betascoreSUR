test_that("efficiency, tuning parameter and sensitivity agree with the paper", {
  expect_lt(max(abs(surare(c(0.1, 0.2, 0.3), 3) - c(0.971, 0.906, 0.826))), 6e-4)
  expect_equal(surare(0, 5), 1)
  # Table 1 of the paper, without the bound 2 / p
  tab <- rbind(c(0.150, 0.228, 0.366), c(0.137, 0.208, 0.331), c(0.119, 0.179, 0.282),
               c(0.093, 0.139, 0.215), c(0.070, 0.103, 0.157))
  p <- c(2, 3, 5, 10, 20)
  for (i in seq_along(p))
    expect_lt(max(abs(surbeta(c(0.05, 0.10, 0.20), p[i], bound = FALSE) - tab[i, ])), 6e-4)
  # surbeta() inverts surare()
  expect_equal(surare(surbeta(0.10, 3, bound = FALSE), 3), 0.90)
  # the bound 2 / p is active for p = 10 and delta = 0.20, and for p = 20
  expect_equal(surbeta(0.20, 10), 0.2)
  expect_equal(surbeta(c(0.10, 0.20), 20), c(0.1, 0.1))
  expect_lt(abs(surbeta(0.05, 20) - 0.070), 6e-4)
  # gross error sensitivity, p = 3
  expect_lt(max(abs(surges(surbeta(c(0.05, 0.10, 0.20), 3), 3) - c(44.8, 28.2, 19.5))), 0.06)
  expect_lt(abs(surges(2 / 3, 3) - 15.8), 0.06)
  expect_gt(surges(2 / 3 - 0.01, 3), surges(2 / 3, 3))
  expect_gt(surges(2 / 3 + 0.01, 3), surges(2 / 3, 3))
})
