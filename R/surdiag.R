#' Classical diagnostics and weights of the restricted fit
#'
#' Computes, for the least squares fit of each equation, the diagonal
#' elements of the Hat matrix, the standardized residuals and Cook's
#' distances, together with the weights of the restricted minimum density
#' power divergence fit, so that the observations which are downweighted by
#' the test can be compared with the high-leverage points and the influential
#' observations of each equation.
#'
#' The usual reference values are \eqn{2k_j/n} for the diagonal elements of
#' the Hat matrix of the \eqn{j}-th equation, with \eqn{k_j} the number of
#' columns of its design matrix, and \eqn{4/n} for Cook's distance.
#'
#' @inheritParams surtest
#' @return An object of class \code{"surdiag"}, a list with the
#'   \eqn{n\times p} matrices \code{leverage}, \code{residuals} and
#'   \code{cook}, the vector \code{weights}, the data frame \code{summary}
#'   (for each observation, the largest leverage, the largest absolute
#'   standardized residual and the largest Cook's distance over the
#'   equations, and the weight), the reference values \code{reference} and
#'   \code{beta}.
#'
#' @references
#' Cook, R. D. (1977). Detection of influential observation in linear
#' regression. \emph{Technometrics} 19, 15-18.
#'
#' @examples
#' set.seed(1)
#' n <- 30
#' X <- cbind(1, matrix(runif(2 * n, -1, 1), n, 2))
#' Y <- X %*% matrix(c(1, 2, -1, -1, 0, 1), 3, 2) + matrix(rnorm(2 * n), n, 2)
#' Y[1:2, ] <- Y[1:2, ] + 6
#' surdiag(Y, X, beta = 0.2)
#' @export
surdiag <- function(Y, X, beta = NULL, delta = 0.10, start = c("ls", "lms"),
                    maxit = 5000, tol = 1e-10) {
  a <- sur_check(Y, X)
  start <- match.arg(start)
  n <- nrow(a$Y); p <- ncol(a$Y)
  b <- sur_beta(beta, delta, p)
  h <- r <- D <- matrix(NA_real_, n, p, dimnames = list(rownames(a$Y), colnames(a$Y)))
  for (j in seq_len(p)) {
    x <- a$Xl[[j]]; y <- a$Y[, j]
    m <- stats::lm(y ~ x - 1)
    h[, j] <- stats::hatvalues(m)
    r[, j] <- stats::rstandard(m)
    D[, j] <- stats::cooks.distance(m)
  }
  w <- surfit(a$Y, a$Xl, beta = b, start = start, maxit = maxit, tol = tol)$weights
  out <- list(leverage = h, residuals = r, cook = D, weights = w,
              summary = data.frame(max.leverage = apply(h, 1, max),
                                   max.abs.residual = apply(abs(r), 1, max),
                                   max.cook = apply(D, 1, max), weight = w,
                                   row.names = rownames(a$Y)),
              reference = list(leverage = 2 * vapply(a$Xl, ncol, integer(1)) / n,
                               cook = 4 / n),
              beta = b)
  class(out) <- "surdiag"
  out
}

#' @export
print.surdiag <- function(x, digits = 3, ...) {
  cat("Diagnostics of the least squares fit of each equation and weights of the\n")
  cat("restricted fit, beta =", format(x$beta, digits = 4), "\n")
  cat("Reference values, leverage",
      paste(format(unique(x$reference$leverage), digits = digits), collapse = ", "),
      "  Cook's distance", format(x$reference$cook, digits = digits), "\n\n")
  print(round(x$summary, digits))
  invisible(x)
}
