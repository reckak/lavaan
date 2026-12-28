# N64: lavInspect(, "cov.all") with conditional.x = TRUE mixes residual
# covariances of the observed variables with total variances of the factors.

d <- HolzingerSwineford1939
vars <- c("x1", "x2", "x3", "f")
v <- lapply(c(TRUE, FALSE), function(condx) {
  fit <- sem("f =~ x1 + x2 + x3 \n f ~ x7 + x9", d, conditional.x = condx)
  lavInspect(fit, "cov.all")[vars, vars]
})
differs(v[[1]], v[[2]], tol = 1e-3)
