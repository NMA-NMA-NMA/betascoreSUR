# Grunfeld data, General Electric, Westinghouse and Diamond Match, the first
# example of the paper

grunfeld3 <- function() {
  e <- new.env()
  data("Grunfeld", package = "AER", envir = e)
  G <- e$Grunfeld
  firms <- c("General Electric", "Westinghouse", "Diamond Match")
  D <- lapply(firms, function(f) { d <- G[G$firm == f, ]; d[order(d$year), ] })
  Y <- sapply(D, function(d) d$invest)
  dimnames(Y) <- list(D[[1]]$year, firms)
  list(Y = Y, X = lapply(D, function(d) cbind(1, d$value, d$capital)))
}

test_that("the table of the Grunfeld example is reproduced", {
  skip_if_not_installed("AER")
  g <- grunfeld3()
  a0 <- surtest(g$Y, g$X, beta = 0)
  expect_lt(abs(a0$statistic - 23.482), 1e-3)
  expect_lt(abs(a0$classical$statistic[1] - 23.482), 1e-3)
  expect_lt(abs(a0$tau - 1.185), 1e-3)
  expect_lt(abs(a0$statistic.corrected - 19.825), 2e-3)
  a2 <- surtest(g$Y, g$X, beta = 0.2)
  expect_lt(abs(a2$statistic - 12.177), 2e-3)
  expect_lt(abs(a2$tau - 0.910), 1e-3)
  expect_lt(abs(a2$statistic.corrected - 13.379), 2e-3)
  expect_lt(abs(a2$p.value.corrected - 0.0039), 1e-4)
  expect_equal(sum(a2$fit$weights < 0.05), 3)
  # the least median of squares start leads to the same restricted fit
  set.seed(1)
  expect_lt(abs(surtest(g$Y, g$X, beta = 0.2, start = "lms")$statistic.corrected - 13.379), 2e-3)
})

test_that("the values at the proposed tuning parameters are reproduced", {
  skip_if_not_installed("AER")
  g <- grunfeld3()
  b <- surbeta(c(0.05, 0.10, 0.20), 3)
  st <- sapply(b, function(bb) surtest(g$Y, g$X, beta = bb)$statistic.corrected)
  expect_lt(max(abs(st - c(21.1937, 12.3834, 2.2367))), 2e-3)
  a <- surtest(g$Y, g$X, delta = 0.10)
  expect_lt(abs(a$fit$n.eff - 14.42), 0.01)
  w <- a$fit$weights[c("1946", "1947", "1948", "1954")]
  expect_lt(max(abs(w - c(0.079, 0.004, 0.000, 0.000))), 0.002)
  dg <- surdiag(g$Y, g$X, delta = 0.10)
  expect_lt(max(abs(unlist(dg$summary["1954", ]) - c(0.472, 1.996, 1.187, 0.000))), 0.002)
  expect_equal(dg$reference$cook, 0.2)
  expect_equal(unname(dg$reference$leverage), rep(0.3, 3))
})
