# N32: lavPredict(type = "yhat") stops in a model without latent variables that
# has both a regression and a covariance of other variables.

fit <- sem("x3 ~ x1 \n x5 ~~ x6", HolzingerSwineford1939)
any(sapply(c("yhat", "resid", "fy"), function(type) {
  fails(lavPredict(fit, type = type))
}))
