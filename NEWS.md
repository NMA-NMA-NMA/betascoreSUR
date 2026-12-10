# betascoreSUR 0.1.0

* First version. Rao's beta-score test of uncorrelatedness of the errors in
  multivariate regression and in seemingly unrelated regressions, with the
  correction for elliptical errors (`surtest()`, `surfit()`, `surpath()`).
* Choice of the tuning parameter from the loss of efficiency under normality
  (`surbeta()`, `surare()`) and gross error sensitivity of the test
  (`surges()`).
* Preliminary screening of the regressors against bad leverage points
  (`surscreen()`), and classical diagnostics of each equation together with
  the weights of the restricted fit (`surdiag()`).
* The test of Breusch and Pagan (1980) and its heteroscedasticity robust
  version of Halunga, Orme and Yamagata (2017), for comparison
  (`surclassical()`).
