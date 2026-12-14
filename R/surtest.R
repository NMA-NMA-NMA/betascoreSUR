#' Rao's beta-score test of uncorrelatedness of the errors
#'
#' Tests the hypothesis that the errors of a multivariate regression model or
#' of a seemingly unrelated regressions model are uncorrelated, with the
#' Rao's \eqn{\beta}-score test-statistic computed on the residuals of the
#' restricted minimum density power divergence fit, and with its correction
#' for elliptical errors.
#'
#' The test-statistic is
#' \eqn{\widetilde{R}_{\beta,n}=2n\widetilde{\kappa}_0^{2}\kappa_1^{-1}
#' \sum_{j<k}\widetilde{R}_{jk,\beta}^{2}}, where
#' \eqn{\widetilde{R}_{jk,\beta}} are the off-diagonal elements of the
#' weighted correlation matrix of the residuals of the restricted fit and
#' \eqn{\kappa_1=2(2\beta+1)^{-p/2-2}}. Under the null hypothesis and normal
#' errors it is asymptotically chi-square with \eqn{p(p-1)/2} degrees of
#' freedom, and under elliptical errors it is asymptotically
#' \eqn{\tau(\beta,g)} times that distribution. The corrected test-statistic
#' divides it by the estimator of \eqn{\tau(\beta,g)} based on cross moments
#' of the standardized residuals, and it is asymptotically chi-square for
#' every elliptical distribution of the errors.
#'
#' For \code{beta = 0} the test-statistic is the Lagrange multiplier
#' test-statistic of Breusch and Pagan (1980) when every equation has a
#' constant.
#'
#' When \code{beta} is not given, the tuning parameter is
#' \code{\link{surbeta}(delta, p)}, the one which loses the fraction
#' \code{delta} of efficiency under normality.
#'
#' @inheritParams surfit
#' @param beta Tuning parameter, \code{beta >= 0}. If \code{NULL} (the
#'   default) it is chosen from \code{delta}.
#' @param delta Loss of efficiency under normality which is tolerated, used
#'   when \code{beta} is \code{NULL}.
#'
#' @return An object of class \code{"surtest"}, a list with components
#'   \code{statistic} (the test-statistic without correction), \code{tau}
#'   (the estimate of the factor), \code{statistic.corrected}, \code{df},
#'   \code{p.value}, \code{p.value.corrected}, \code{R} (the weighted
#'   correlation matrix of the residuals), \code{beta}, \code{fit} (the
#'   object returned by \code{\link{surfit}}) and \code{classical} (the tests
#'   returned by \code{\link{surclassical}}).
#'
#' @references
#' Martin, N. (2026). Robust Rao's score tests for the correlation of the
#' errors in seemingly unrelated regressions. arXiv:2612.17820v1. \url{https://arxiv.org/abs/2612.17820v1}
#'
#' Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
#' matrices under elliptical distributions. arXiv:2612.12504v1.
#' \url{https://arxiv.org/abs/2612.12504v1}
#'
#' @seealso \code{\link{surpath}}, \code{\link{surbeta}},
#'   \code{\link{surscreen}}, \code{\link{surdiag}}.
#' @examples
#' set.seed(1)
#' n <- 100
#' X <- cbind(1, matrix(runif(2 * n, -1, 1), n, 2))
#' Y <- X %*% matrix(c(1, 2, -1, -1, 0, 1), 3, 2) + matrix(rnorm(2 * n), n, 2)
#' Y[1:5, ] <- Y[1:5, ] + 6          # outlying responses
#' surtest(Y, X, beta = 0)           # classical test, it rejects
#' surtest(Y, X, delta = 0.10)       # beta chosen from the loss of efficiency
#' @export
surtest <- function(Y, X, beta = NULL, delta = 0.10, start = c("ls", "lms"),
                    maxit = 5000, tol = 1e-10) {
  a <- sur_check(Y, X)
  start <- match.arg(start)
  b <- sur_beta(beta, delta, ncol(a$Y))
  fit <- surfit(a$Y, a$Xl, beta = b, start = start, maxit = maxit, tol = tol)
  s <- sur_statistic(fit)
  out <- list(statistic = s$statistic, tau = s$tau,
              statistic.corrected = s$statistic / s$tau, df = s$df,
              p.value = stats::pchisq(s$statistic, s$df, lower.tail = FALSE),
              p.value.corrected = stats::pchisq(s$statistic / s$tau, s$df,
                                                lower.tail = FALSE),
              R = s$R, beta = b, fit = fit,
              classical = surclassical(a$Y, a$Xl))
  class(out) <- "surtest"
  out
}

#' @export
print.surtest <- function(x, digits = 4, ...) {
  cat("Rao's beta-score test of uncorrelatedness of the errors, beta =",
      format(x$beta, digits = digits), "\n\n")
  tab <- data.frame(statistic = c(x$statistic, x$statistic.corrected),
                    df = x$df,
                    p.value = c(x$p.value, x$p.value.corrected),
                    row.names = c("without correction", "corrected"))
  print(format(tab, digits = digits))
  cat("\nestimate of tau", format(x$tau, digits = digits),
      "  effective sample size", format(x$fit$n.eff, digits = digits), "of",
      length(x$fit$weights), "  smallest weight",
      format(min(x$fit$weights), digits = 2), "\n")
  if (!x$fit$converged)
    cat("The iteration of the restricted fit did not converge.\n")
  cat("\nClassical tests\n")
  print(format(x$classical, digits = digits), row.names = FALSE)
  invisible(x)
}

#' Classical tests of uncorrelatedness of the errors
#'
#' Computes, from the least squares residuals of each equation, the Lagrange
#' multiplier test of diagonality of Breusch and Pagan (1980) and its
#' heteroscedasticity robust version of Halunga, Orme and Yamagata (2017),
#' both referred to the chi-square distribution with \eqn{p(p-1)/2} degrees
#' of freedom.
#'
#' With \eqn{\widehat{\epsilon}_{ij}} the least squares residuals, the first
#' test-statistic is \eqn{n\sum_{j<k}r_{jk}^{2}}, with
#' \eqn{r_{jk}=\sum_i\widehat{\epsilon}_{ij}\widehat{\epsilon}_{ik}/
#' (\sum_i\widehat{\epsilon}_{ij}^{2}\sum_i\widehat{\epsilon}_{ik}^{2})^{1/2}},
#' the sample correlations of the residuals when every equation has a
#' constant, and the second one is \eqn{\sum_{j<k}\widehat{\gamma}_{jk}^{2}},
#' with \eqn{\widehat{\gamma}_{jk}=\sum_i\widehat{\epsilon}_{ij}
#' \widehat{\epsilon}_{ik}/(\sum_i\widehat{\epsilon}_{ij}^{2}
#' \widehat{\epsilon}_{ik}^{2})^{1/2}}.
#'
#' @inheritParams surfit
#' @return A data frame with one row for each test and columns \code{test},
#'   \code{statistic}, \code{df} and \code{p.value}.
#'
#' @references
#' Breusch, T. S. and Pagan, A. R. (1980). The Lagrange multiplier test and
#' its applications to model specification in econometrics. \emph{The Review
#' of Economic Studies} 47, 239-253.
#'
#' Halunga, A. G., Orme, C. D. and Yamagata, T. (2017). A heteroskedasticity
#' robust Breusch-Pagan test for contemporaneous correlation in dynamic panel
#' data models. \emph{Journal of Econometrics} 198, 209-230.
#'
#' @examples
#' set.seed(1)
#' n <- 100
#' X <- cbind(1, matrix(runif(2 * n, -1, 1), n, 2))
#' Y <- X %*% matrix(c(1, 2, -1, -1, 0, 1), 3, 2) + matrix(rnorm(2 * n), n, 2)
#' surclassical(Y, X)
#' @export
surclassical <- function(Y, X) {
  a <- sur_check(Y, X)
  n <- nrow(a$Y); p <- ncol(a$Y)
  U <- sur_ls_residuals(a$Y, a$Xl)
  up <- upper.tri(diag(p))
  Num <- crossprod(U); Den <- crossprod(U^2)
  d <- diag(Num)
  bp  <- n * sum((Num^2 / outer(d, d))[up])
  hoy <- sum((Num^2 / Den)[up])
  df <- p * (p - 1) / 2
  data.frame(test = c("Breusch and Pagan", "Halunga, Orme and Yamagata"),
             statistic = c(bp, hoy), df = df,
             p.value = stats::pchisq(c(bp, hoy), df, lower.tail = FALSE))
}
