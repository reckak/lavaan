# N39: the distances of the residuals (type = "resid", mdist = TRUE) depend on
# the units of the variables in a model with a covariate.

d <- HolzingerSwineford1939
dist <- lapply(c(1, 30), function(units) {
  d$x1 <- units * d$x1
  fit <- sem("f =~ x2 + x1 + x3 \n f ~ x4", d)
  attr(lavPredict(fit, type = "resid", mdist = TRUE), "mdist")[[1]]
})
differs(dist[[2]], dist[[1]], tol = 1e-3)
