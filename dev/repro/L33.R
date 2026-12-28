# L33: efa() with estimator = "GLS": a correlation matrix gives another test
# statistic than the covariance matrix, although this estimator does not depend
# on the scale of the variables.

d <- HolzingerSwineford1939[paste0("x", 1:9)]
chisq <- sapply(list(cor(d), cov(d)), function(s) {
  fit <- quiet(efa(sample_cov = s, sample_nobs = 301, nfactors = 2,
                   estimator = "GLS"))
  fitMeasures(fit[[1]], "chisq")
})
differs(chisq[1], chisq[2], tol = 0.01)
