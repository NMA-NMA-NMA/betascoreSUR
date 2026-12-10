#' The test over a grid of values of the tuning parameter
#'
#' Computes the Rao's \eqn{\beta}-score test of uncorrelatedness of the
#' errors, with its correction, and the effective sample size of the
#' restricted fit over a grid of values of \eqn{\beta}. A discontinuity of
#' the test-statistic as a function of \eqn{\beta} shows that the solution of
#' the estimating equations which is reached has changed.
#'
#' @inheritParams surfit
#' @param beta Grid of values of the tuning parameter.
#'
#' @return An object of class \code{"surpath"}, a data frame with columns
#'   \code{beta}, \code{statistic}, \code{tau}, \code{corrected},
#'   \code{p.value} (of the corrected test), \code{n.eff}, \code{min.weight}
#'   and \code{converged}, and attributes \code{p}, \code{df} and \code{n}.
#'
#' @seealso \code{\link{surtest}}.
#' @examples
#' set.seed(1)
#' n <- 100
#' X <- cbind(1, matrix(runif(2 * n, -1, 1), n, 2))
#' Y <- X %*% matrix(c(1, 2, -1, -1, 0, 1), 3, 2) + matrix(rnorm(2 * n), n, 2)
#' Y[1:5, ] <- Y[1:5, ] + 6
#' pa <- surpath(Y, X, beta = seq(0, 0.4, by = 0.05))
#' pa
#' plot(pa)
#' @export
surpath <- function(Y, X, beta = seq(0, 0.4, by = 0.01), start = c("ls", "lms"),
                    maxit = 5000, tol = 1e-10) {
  a <- sur_check(Y, X)
  start <- match.arg(start)
  rows <- lapply(beta, function(b) {
    fit <- surfit(a$Y, a$Xl, beta = b, start = start, maxit = maxit, tol = tol)
    s <- sur_statistic(fit)
    data.frame(beta = b, statistic = s$statistic, tau = s$tau,
               corrected = s$statistic / s$tau,
               p.value = stats::pchisq(s$statistic / s$tau, s$df, lower.tail = FALSE),
               n.eff = fit$n.eff, min.weight = min(fit$weights),
               converged = fit$converged)
  })
  out <- do.call(rbind, rows)
  attr(out, "p") <- ncol(a$Y)
  attr(out, "df") <- ncol(a$Y) * (ncol(a$Y) - 1) / 2
  attr(out, "n") <- nrow(a$Y)
  class(out) <- c("surpath", "data.frame")
  out
}

#' @export
print.surpath <- function(x, digits = 4, ...) {
  cat("Rao's beta-score test of uncorrelatedness of the errors,",
      attr(x, "df"), "degrees of freedom\n\n")
  print(format(as.data.frame(unclass(x)), digits = digits), row.names = FALSE)
  invisible(x)
}

#' Plot of the test against the tuning parameter
#'
#' Plots the corrected test-statistic, with the critical value, and the
#' effective sample size as functions of \eqn{\beta}. The vertical lines are
#' the values \code{\link{surbeta}(delta, p)}.
#'
#' @param x An object of class \code{"surpath"}.
#' @param delta Losses of efficiency whose tuning parameters are marked.
#' @param level Nominal level of the critical value.
#' @param ... Further arguments, not used.
#' @return The object \code{x}, invisibly.
#' @export
plot.surpath <- function(x, delta = c(0.05, 0.10, 0.20), level = 0.05, ...) {
  op <- graphics::par(mfrow = c(1, 2)); on.exit(graphics::par(op))
  bd <- surbeta(delta, attr(x, "p"))
  crit <- stats::qchisq(1 - level, attr(x, "df"))
  graphics::plot(x$beta, x$corrected, type = "p", pch = 20, xlab = expression(beta),
                 ylab = "Corrected test-statistic",
                 ylim = range(0, x$corrected, crit, finite = TRUE))
  graphics::abline(h = crit, lty = 2)
  graphics::abline(v = bd, lty = 3)
  graphics::plot(x$beta, x$n.eff, type = "p", pch = 20, xlab = expression(beta),
                 ylab = "Effective sample size", ylim = c(0, attr(x, "n")))
  graphics::abline(v = bd, lty = 3)
  invisible(x)
}
