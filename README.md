# betascoreSUR

Robust Rao's beta-score test of uncorrelatedness of the errors of a
multivariate regression model and of a seemingly unrelated regressions model.
The test is built on the restricted minimum density power divergence
estimators, for which the regression coefficients are estimated by weighted
least squares with one weight for each observation, and the test-statistic is
divided by an estimate of the factor tau(beta, g) of its distribution under
the null hypothesis, so that the asymptotic size is kept for every elliptical
distribution of the errors. The tuning parameter `beta >= 0` balances
robustness and efficiency, and `beta = 0` gives the Lagrange multiplier test
of diagonality of Breusch and Pagan (1980).

The package extends to regression the tests of
[betascoreCor](https://github.com/NMA-NMA-NMA/betascoreCor) and
[betascoreCorEllip](https://github.com/NMA-NMA-NMA/betascoreCorEllip).

## Installation

```r
# install.packages("remotes")
remotes::install_github("NMA-NMA-NMA/betascoreSUR")
```

## Example

```r
library(betascoreSUR)
data("Grunfeld", package = "AER")
firms <- c("General Electric", "Westinghouse", "Diamond Match")
D <- lapply(firms, function(f) {
  d <- Grunfeld[Grunfeld$firm == f, ]
  d[order(d$year), ]
})
Y <- sapply(D, function(d) d$invest)
colnames(Y) <- firms
X <- lapply(D, function(d) cbind(const = 1, value = d$value, capital = d$capital))

surbeta(c(0.05, 0.10, 0.20), p = 3)     # tuning parameter from the loss of efficiency
surtest(Y, X, delta = 0.10)             # corrected test at beta = surbeta(0.10, 3)
plot(surpath(Y, X))                     # test-statistic and effective sample size against beta
surdiag(Y, X, delta = 0.10)             # leverages, residuals, Cook's distances and weights
```

## References

Martin, N. (2026). Robust Rao's score tests for the correlation of the errors
in seemingly unrelated regressions. arXiv:2612.17820v1. <https://arxiv.org/abs/2612.17820v1>

Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
matrices under elliptical distributions. arXiv:2612.12504v1.
<https://arxiv.org/abs/2612.12504v1>

Martin, N. and Almaraz, E. (2026). Rao's score tests on correlation matrices.
arXiv:2012.14238v3. <https://arxiv.org/abs/2012.14238v3>
