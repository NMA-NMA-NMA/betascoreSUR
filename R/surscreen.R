#' Screening of the regressors
#'
#' Finds the observations which are not high-leverage points according to the
#' robust distances of their regressors. The squared robust distance is
#' computed with the minimum covariance determinant estimators of location
#' and scatter, and an observation is retained when it does not exceed the
#' quantile \code{level} of the chi-square distribution with as many degrees
#' of freedom as regressors.
#'
#' The diagonal elements of the Hat matrix are
#' \eqn{h_{ii}=1/n+d_{0,i}^{2}/(n-1)}, with \eqn{d_{0,i}^{2}} the squared
#' Mahalanobis distance of the regressors, the constant excluded, with
#' respect to their sample mean vector and sample variance-covariance matrix,
#' so the screening is a robust version of the detection of high-leverage
#' points. Since it depends on the regressors only, the test applied to the
#' retained observations keeps its distribution under the null hypothesis. It
#' does not distinguish the bad leverage points from the good ones.
#'
#' The minimum covariance determinant estimator
#' (\code{\link[MASS]{cov.rob}}) uses random subsamples, so the seed should
#' be set for reproducibility.
#'
#' @param x A numeric matrix or data frame with the regressors, without the
#'   column of ones. In seemingly unrelated regressions, the regressors of
#'   all the equations, each one once.
#' @param level Quantile of the chi-square distribution used as cut-off.
#' @return A logical vector, \code{TRUE} for the observations which are
#'   retained, with the squared robust distances and the cut-off as
#'   attributes \code{distance} and \code{cutoff}.
#'
#' @references
#' Rousseeuw, P. J. (1984). Least median of squares regression.
#' \emph{Journal of the American Statistical Association} 79, 871-880.
#'
#' @examples
#' set.seed(1)
#' n <- 100
#' x <- matrix(runif(2 * n, -1, 1), n, 2)
#' x[1:5, 1] <- 5                                  # high-leverage points
#' E <- matrix(rnorm(2 * n), n, 2)
#' E[1:5, ] <- E[1:5, ] + 6                        # which do not follow the model
#' X <- cbind(1, x)
#' Y <- X %*% matrix(c(1, 2, -1, -1, 0, 1), 3, 2) + E
#' keep <- surscreen(x)
#' table(keep)
#' surtest(Y[keep, ], X[keep, ], beta = 0.2)
#' @export
surscreen <- function(x, level = 0.975) {
  x <- as.matrix(x)
  if (!is.numeric(x) || anyNA(x)) stop("'x' must be a numeric matrix without missing values")
  if (any(apply(x, 2, stats::var) == 0))
    stop("'x' must not contain constant columns")
  mcd <- MASS::cov.rob(x, method = "mcd")
  d2 <- stats::mahalanobis(x, mcd$center, mcd$cov)
  cutoff <- stats::qchisq(level, ncol(x))
  keep <- d2 <= cutoff
  attr(keep, "distance") <- d2
  attr(keep, "cutoff") <- cutoff
  keep
}
