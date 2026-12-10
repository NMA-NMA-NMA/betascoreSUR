# High School and Beyond data, the second example of the paper

test_that("the table of the High School and Beyond example is reproduced", {
  skip_if_not_installed("openintro")
  e <- new.env()
  data("hsb2", package = "openintro", envir = e)
  h <- e$hsb2
  female <- as.numeric(h$gender == "female")
  middle <- as.numeric(h$ses == "middle")
  high   <- as.numeric(h$ses == "high")
  Y <- cbind(read = h$read, math = h$math)
  X <- list(cbind(1, female, middle, high, h$socst),
            cbind(1, female, middle, high, h$science))
  a0 <- surtest(Y, X, beta = 0)
  expect_lt(abs(a0$statistic - 7.771), 1e-3)
  expect_lt(abs(a0$statistic.corrected - 6.785), 2e-3)
  a2 <- surtest(Y, X, beta = 0.2)
  expect_lt(abs(a2$statistic - 11.140), 2e-3)
  expect_lt(abs(a2$statistic.corrected - 10.681), 2e-3)
  expect_lt(abs(min(a2$fit$weights) - 0.176), 1e-3)
  st <- sapply(surbeta(c(0.05, 0.10, 0.20), 2), function(b)
    surtest(Y, X, beta = b)$statistic.corrected)
  expect_lt(max(abs(st - c(10.130, 10.897, 11.341))), 2e-3)
})
