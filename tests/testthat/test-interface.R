sim <- function(n = 80, p = 3, seed = 1) {
  set.seed(seed)
  x <- matrix(runif(2 * n, -1, 1), n, 2)
  X <- cbind(1, x)
  B <- rbind(c(1, -1, 0.5), c(2, 0, 1), c(-1, 1, 3))
  list(Y = X %*% B + matrix(rnorm(n * p), n, p), X = X, x = x)
}

test_that("a common design matrix and a list of design matrices agree", {
  d <- sim()
  a <- surtest(d$Y, d$X, beta = 0.2)
  b <- surtest(d$Y, list(d$X, d$X, d$X), beta = 0.2)
  expect_equal(a$statistic, b$statistic)
  expect_equal(a$statistic.corrected, b$statistic.corrected)
  expect_true(a$fit$converged)
  expect_equal(a$df, 3)
})

test_that("beta = 0 gives least squares and the test of Breusch and Pagan", {
  d <- sim()
  a <- surtest(d$Y, d$X, beta = 0)
  expect_equal(a$fit$weights, rep(1, nrow(d$Y)))
  expect_equal(a$fit$n.eff, nrow(d$Y))
  expect_equal(unname(a$fit$coefficients[[1]]),
               unname(coef(lm(d$Y[, 1] ~ d$X - 1))), tolerance = 1e-8)
  expect_equal(a$statistic, a$classical$statistic[1], tolerance = 1e-8)
  U <- residuals(lm(d$Y ~ d$X - 1))
  expect_equal(a$statistic, nrow(d$Y) * sum(cor(U)[upper.tri(diag(3))]^2),
               tolerance = 1e-8)
})

test_that("the tuning parameter is chosen from delta when beta is not given", {
  d <- sim()
  expect_equal(surtest(d$Y, d$X, delta = 0.10)$beta, surbeta(0.10, 3))
  expect_equal(surdiag(d$Y, d$X, delta = 0.05)$beta, surbeta(0.05, 3))
})

test_that("outlying responses are downweighted", {
  d <- sim()
  d$Y[1:4, ] <- d$Y[1:4, ] + 8
  a <- surtest(d$Y, d$X, beta = 0.2)
  expect_lt(max(a$fit$weights[1:4]), 0.01)
  expect_gt(a$classical$statistic[1], a$statistic.corrected)
})

test_that("surpath, surdiag and surscreen return what they document", {
  d <- sim()
  pa <- surpath(d$Y, d$X, beta = c(0, 0.1, 0.2))
  expect_s3_class(pa, "surpath")
  expect_equal(nrow(pa), 3)
  expect_equal(pa$corrected[3], surtest(d$Y, d$X, beta = 0.2)$statistic.corrected)
  dg <- surdiag(d$Y, d$X, beta = 0.2)
  expect_equal(dim(dg$leverage), dim(d$Y))
  expect_equal(unname(dg$leverage[, 1]), unname(hatvalues(lm(d$Y[, 1] ~ d$X - 1))))
  expect_equal(nrow(dg$summary), nrow(d$Y))
  set.seed(2)
  x <- d$x; x[1:4, 1] <- 5
  keep <- surscreen(x)
  expect_type(keep, "logical")
  expect_length(keep, nrow(x))
  expect_false(any(keep[1:4]))
})

test_that("wrong arguments are detected", {
  d <- sim()
  expect_error(surtest(d$Y, d$X, beta = -1))
  expect_error(surtest(d$Y[, 1, drop = FALSE], d$X, beta = 0))
  expect_error(surtest(d$Y, list(d$X, d$X), beta = 0))
  expect_error(surtest(d$Y, cbind(d$X, d$X[, 2]), beta = 0))
  expect_error(surscreen(d$X))
  expect_error(surbeta(1.2, 3))
})
