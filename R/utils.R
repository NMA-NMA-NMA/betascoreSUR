# Internal functions ------------------------------------------------------------

# Checks the responses and the design matrices. Returns the matrix of
# responses and a list with one design matrix for each equation.
sur_check <- function(Y, X) {
  Y <- as.matrix(Y)
  if (!is.numeric(Y)) stop("'Y' must be a numeric matrix or data frame")
  storage.mode(Y) <- "double"
  if (anyNA(Y)) stop("'Y' contains missing values")
  n <- nrow(Y); p <- ncol(Y)
  if (p < 2L) stop("'Y' must have at least two columns")
  if (is.null(colnames(Y))) colnames(Y) <- paste0("y", seq_len(p))
  common <- !is.list(X) || is.data.frame(X)
  Xl <- if (common) rep(list(as.matrix(X)), p) else lapply(X, as.matrix)
  if (length(Xl) != p)
    stop("'X' must be a matrix or a list with one design matrix for each column of 'Y'")
  for (j in seq_len(p)) {
    x <- Xl[[j]]
    if (!is.numeric(x)) stop("the design matrices must be numeric")
    storage.mode(x) <- "double"
    if (anyNA(x)) stop("the design matrices contain missing values")
    if (nrow(x) != n) stop("the design matrices must have as many rows as 'Y'")
    if (qr(x)$rank < ncol(x))
      stop("the design matrix of equation ", j, " is not of full column rank")
    if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)) - 1L)
    Xl[[j]] <- x
  }
  if (n <= p + max(vapply(Xl, ncol, integer(1))))
    stop("there are too few observations")
  names(Xl) <- colnames(Y)
  list(Y = Y, Xl = Xl, common = common)
}

sur_check_beta <- function(beta) {
  if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta) || beta < 0)
    stop("'beta' must be a single non-negative number")
  beta
}

# Tuning parameter, either the value supplied or the one given by surbeta()
sur_beta <- function(beta, delta, p)
  if (is.null(beta)) surbeta(delta, p) else sur_check_beta(beta)

# Least squares residuals of each equation
sur_ls_residuals <- function(Y, Xl)
  vapply(seq_len(ncol(Y)), function(j)
    as.vector(Y[, j] - Xl[[j]] %*% qr.solve(Xl[[j]], Y[, j])), numeric(nrow(Y)))

# Test-statistic, correction and weighted correlation matrix of the residuals
# at a restricted fit
sur_statistic <- function(fit) {
  E <- fit$residuals; W <- fit$weights; b <- fit$beta
  n <- nrow(E); p <- ncol(E)
  Z  <- sweep(E, 2, sqrt(fit$variances), "/")
  Rm <- crossprod(Z * W, Z) / n / fit$kappa0
  k1 <- 2 * (2 * b + 1)^(-p / 2 - 2)
  stat <- 2 * n * fit$kappa0^2 / k1 * sum(Rm[upper.tri(Rm)]^2)
  Z2 <- Z^2
  tau <- (1 + 2 * b)^(p / 2 + 2) / (n * p * (p - 1)) *
    sum(W^2 * (rowSums(Z2)^2 - rowSums(Z2^2)))
  dimnames(Rm) <- list(colnames(E), colnames(E))
  list(statistic = stat, tau = tau, R = Rm, df = p * (p - 1) / 2)
}
