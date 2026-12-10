#' Asymptotic relative efficiency under normality
#'
#' Asymptotic relative efficiency of the Rao's \eqn{\beta}-score test with
#' respect to the classical Rao's score test under normality,
#' \eqn{(1+2\beta)^{p/2+2}/(1+\beta)^{p+4}}, which does not depend on the
#' design matrix.
#'
#' @param beta Tuning parameter, \code{beta >= 0}.
#' @param p Number of equations.
#' @return The efficiency, a number in \eqn{(0,1]}.
#' @seealso \code{\link{surbeta}}, its inverse.
#' @examples
#' surare(c(0.1, 0.2, 0.3), p = 3)
#' @export
surare <- function(beta, p) {
  if (any(beta < 0)) stop("'beta' must be non-negative")
  (1 + 2 * beta)^(p / 2 + 2) / (1 + beta)^(p + 4)
}

#' Choice of the tuning parameter
#'
#' Tuning parameter obtained from the loss of efficiency under normality
#' which is tolerated. The largest value with asymptotic relative efficiency
#' \eqn{1-\delta} under normality is
#' \eqn{\beta_\delta(p)=u/(1-u)}, with
#' \eqn{u=\{1-(1-\delta)^{2/(p+4)}\}^{1/2}}, and among the values which attain
#' that efficiency the gross error sensitivity of the test is minimized by
#' \eqn{\beta^{\ast}_\delta(p)=\min\{\beta_\delta(p),2/p\}}.
#'
#' @param delta Loss of efficiency under normality, in \eqn{(0,1)}.
#' @param p Number of equations.
#' @param bound If \code{TRUE} (the default) the value
#'   \eqn{\beta^{\ast}_\delta(p)} is returned, and \eqn{\beta_\delta(p)}
#'   otherwise.
#' @return The tuning parameter.
#' @seealso \code{\link{surare}}, \code{\link{surges}}.
#' @examples
#' surbeta(c(0.05, 0.10, 0.20), p = 3)
#' surare(surbeta(0.10, p = 3), p = 3)
#' @export
surbeta <- function(delta, p, bound = TRUE) {
  if (any(delta <= 0 | delta >= 1)) stop("'delta' must lie in (0, 1)")
  if (any(p < 2)) stop("'p' must be at least 2")
  u <- sqrt(1 - (1 - delta)^(2 / (p + 4)))
  b <- u / (1 - u)
  if (bound) pmin(b, 2 / p) else b
}

#' Gross error sensitivity of the test
#'
#' Supremum of the second-order influence function of the Rao's
#' \eqn{\beta}-score test of uncorrelatedness under normal errors,
#' \eqn{4(p-1)(2\beta+1)^{p/2+2}/(pe^{2}\beta^{2})}, which is finite for
#' \eqn{\beta>0}, decreasing for \eqn{\beta<2/p} and increasing for
#' \eqn{\beta>2/p}.
#'
#' @param beta Tuning parameter, \code{beta > 0}.
#' @param p Number of equations.
#' @return The gross error sensitivity, \code{Inf} for \code{beta = 0}.
#' @seealso \code{\link{surbeta}}.
#' @examples
#' surges(surbeta(c(0.05, 0.10, 0.20), p = 3), p = 3)
#' @export
surges <- function(beta, p) {
  if (any(beta < 0)) stop("'beta' must be non-negative")
  4 * (p - 1) * (2 * beta + 1)^(p / 2 + 2) / (p * exp(2) * beta^2)
}
