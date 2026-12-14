#' betascoreSUR: Robust Rao's Score Tests for the Correlation of the Errors in
#' Seemingly Unrelated Regressions
#'
#' Rao's \eqn{\beta}-score test of uncorrelatedness of the errors of a
#' multivariate regression model and of a seemingly unrelated regressions
#' model, built on the restricted minimum density power divergence estimators
#' and corrected so that it keeps its asymptotic size over the whole family of
#' elliptical distributions of the errors. A tuning parameter
#' \eqn{\beta \ge 0} balances robustness and efficiency, and \eqn{\beta = 0}
#' gives the Lagrange multiplier test of diagonality of Breusch and Pagan
#' (1980).
#'
#' The main functions are
#' \describe{
#'   \item{\code{\link{surtest}}}{the test at a single value of \eqn{\beta},
#'     with the classical tests of the same hypothesis;}
#'   \item{\code{\link{surpath}}}{the test-statistic and the effective sample
#'     size over a grid of values of \eqn{\beta}, with a \code{plot} method;}
#'   \item{\code{\link{surfit}}}{the restricted minimum density power
#'     divergence estimators;}
#'   \item{\code{\link{surbeta}}}{the tuning parameter chosen from the loss of
#'     efficiency under normality, with \code{\link{surare}} and
#'     \code{\link{surges}} for the efficiency and the gross error
#'     sensitivity;}
#'   \item{\code{\link{surscreen}}}{the preliminary screening of the
#'     regressors against bad leverage points;}
#'   \item{\code{\link{surdiag}}}{the leverages, standardized residuals and
#'     Cook's distances of each equation, with the weights of the restricted
#'     fit;}
#'   \item{\code{\link{surclassical}}}{the test of Breusch and Pagan and its
#'     heteroscedasticity robust version.}
#' }
#'
#' @references
#' Breusch, T. S. and Pagan, A. R. (1980). The Lagrange multiplier test and
#' its applications to model specification in econometrics. \emph{The Review
#' of Economic Studies} 47, 239-253.
#'
#' Martin, N. (2026). Robust Rao's score tests for the correlation of the
#' errors in seemingly unrelated regressions. arXiv:2612.17820v1. \url{https://arxiv.org/abs/2612.17820v1}
#'
#' Martin, N. and Almaraz, E. (2026). Rao's score tests on correlation
#' matrices. arXiv:2012.14238v3. \url{https://arxiv.org/abs/2012.14238v3}
#'
#' Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
#' matrices under elliptical distributions. arXiv:2612.12504v1.
#' \url{https://arxiv.org/abs/2612.12504v1}
#'
#' @importFrom graphics abline par plot
#' @importFrom stats cooks.distance hatvalues lm mahalanobis median pchisq
#'   qchisq qnorm rstandard var
#' @keywords internal
"_PACKAGE"
