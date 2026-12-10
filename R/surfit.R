#' Restricted minimum density power divergence estimators
#'
#' Computes the minimum density power divergence estimators of the regression
#' coefficients and of the diagonal elements of the scatter matrix of the
#' errors, restricted to the hypothesis of uncorrelatedness, in the
#' multivariate regression model and in the seemingly unrelated regressions
#' model. For \code{beta = 0} they are the least squares estimators of each
#' equation and the mean squares of their residuals.
#'
#' The estimating equations are solved by iteratively reweighted least
#' squares. Given the weights
#' \eqn{w_i=\exp\{-\frac{\beta}{2}\sum_{j}\epsilon_{ij}^{2}/\sigma_{j}^{2}\}},
#' one for each observation, the coefficients of each equation are estimated
#' by weighted least squares and the diagonal elements of the scatter matrix
#' by the weighted mean squares of the residuals divided by
#' \eqn{\kappa_0=\frac{1}{n}\sum_i w_i-\beta(\beta+1)^{-(p/2+1)}}, and the
#' weights are computed again until the estimates do not change.
#'
#' Since the weights are not monotone functions of the residuals, the
#' estimating equations can have more than one solution, and the one which is
#' reached depends on the starting value. The start \code{"ls"} is the least
#' squares fit of each equation and \code{"lms"} is its least median of
#' squares fit (\code{\link[MASS]{lqs}}), which uses random subsamples, so the
#' seed should be set for reproducibility. Comparing the two starts is a
#' diagnostic of the solution.
#'
#' @param Y A numeric matrix or data frame of responses, one row per
#'   observation and one column per equation.
#' @param X The design matrix, with the column of ones if there is a constant,
#'   when all the equations have the same regressors (multivariate
#'   regression), or a list with one design matrix for each equation
#'   (seemingly unrelated regressions).
#' @param beta Tuning parameter, \code{beta >= 0}.
#' @param start Starting value, \code{"ls"} (the default) or \code{"lms"}.
#' @param maxit Maximum number of iterations.
#' @param tol Convergence tolerance, on the largest absolute change of the
#'   estimates.
#'
#' @return An object of class \code{"surfit"}, a list with components
#'   \code{coefficients} (a list with the coefficients of each equation),
#'   \code{variances} (the diagonal elements of the scatter matrix),
#'   \code{weights}, \code{residuals}, \code{kappa0}, \code{n.eff} (the
#'   effective sample size, \eqn{(\sum_i w_i)^2/\sum_i w_i^2}),
#'   \code{iterations}, \code{converged}, \code{beta} and \code{start}.
#'
#' @references
#' Ghosh, A. and Basu, A. (2013). Robust estimation for independent
#' non-homogeneous observations using density power divergence with
#' applications to linear regression. \emph{Electronic Journal of Statistics}
#' 7, 2420-2456.
#'
#' @seealso \code{\link{surtest}}, which calls this function.
#' @examples
#' set.seed(1)
#' n <- 100
#' X <- cbind(1, matrix(runif(2 * n, -1, 1), n, 2))
#' Y <- X %*% matrix(c(1, 2, -1, -1, 0, 1), 3, 2) + matrix(rnorm(2 * n), n, 2)
#' Y[1:5, ] <- Y[1:5, ] + 6
#' surfit(Y, X, beta = 0.2)
#' @export
surfit <- function(Y, X, beta = 0, start = c("ls", "lms"), maxit = 5000,
                   tol = 1e-10) {
  a <- sur_check(Y, X); Y <- a$Y; Xl <- a$Xl
  b <- sur_check_beta(beta)
  start <- match.arg(start)
  n <- nrow(Y); p <- ncol(Y)

  G <- vector("list", p); s2 <- numeric(p)
  for (j in seq_len(p)) {
    if (start == "ls" || b == 0) {
      G[[j]] <- qr.solve(Xl[[j]], Y[, j])
      s2[j]  <- mean((Y[, j] - Xl[[j]] %*% G[[j]])^2)
    } else {
      G[[j]] <- stats::coef(MASS::lqs(Xl[[j]], Y[, j], intercept = FALSE,
                                      method = "lms"))
      s2[j]  <- stats::median((Y[, j] - Xl[[j]] %*% G[[j]])^2) / stats::qnorm(0.75)^2
    }
  }
  res <- function(G)
    vapply(seq_len(p), function(j) as.vector(Y[, j] - Xl[[j]] %*% G[[j]]), numeric(n))
  E  <- res(G)
  cb <- b * (b + 1)^(-(p / 2 + 1))
  converged <- FALSE
  for (it in seq_len(maxit)) {
    W  <- exp(-0.5 * b * rowSums(sweep(E^2, 2, s2, "/")))
    Gn <- lapply(seq_len(p), function(j) {
      XW <- Xl[[j]] * W
      as.vector(solve(crossprod(XW, Xl[[j]]), crossprod(XW, Y[, j])))
    })
    E   <- res(Gn)
    k0  <- mean(W) - cb
    s2n <- colMeans(W * E^2) / k0
    d   <- max(abs(unlist(Gn) - unlist(G)), abs(s2n - s2))
    G <- Gn; s2 <- s2n
    if (!is.finite(d) || k0 <= 0) break
    if (d < tol) { converged <- TRUE; break }
  }
  W  <- exp(-0.5 * b * rowSums(sweep(E^2, 2, s2, "/")))
  k0 <- mean(W) - cb
  for (j in seq_len(p)) names(G[[j]]) <- colnames(Xl[[j]])
  names(G) <- names(s2) <- colnames(Y)
  dimnames(E) <- dimnames(Y)
  names(W) <- rownames(Y)
  out <- list(coefficients = G, variances = s2, weights = W, residuals = E,
              kappa0 = k0, n.eff = sum(W)^2 / sum(W^2), iterations = it,
              converged = converged, beta = b, start = start)
  class(out) <- "surfit"
  out
}

#' @export
print.surfit <- function(x, digits = 4, ...) {
  cat("Restricted minimum density power divergence estimators, beta =",
      format(x$beta, digits = digits), "\n")
  cat("Null hypothesis, uncorrelatedness of the errors\n\n")
  for (j in seq_along(x$coefficients)) {
    cat("Equation", names(x$coefficients)[j], "\n")
    print(x$coefficients[[j]], digits = digits)
  }
  cat("\nDiagonal elements of the scatter matrix\n")
  print(x$variances, digits = digits)
  cat("\nEffective sample size", format(x$n.eff, digits = digits), "of",
      length(x$weights), "  smallest weight",
      format(min(x$weights), digits = 2), "\n")
  if (!x$converged)
    cat("The iteration did not converge in", x$iterations, "iterations.\n")
  invisible(x)
}
