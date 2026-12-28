# N23: lavPredict(type = "resid", mdist = TRUE) stops with "'a' is 0-diml" in a
# model without latent variables. For one dependent variable, the squared
# distance is the squared residual divided by the residual variance.

d <- HolzingerSwineford1939
fit <- sem("x3 ~ x1 + x2", d, meanstructure = TRUE)
ref <- residuals(lm(x3 ~ x1 + x2, d))^2
fails(out <- lavPredict(fit, type = "resid", mdist = TRUE)) ||
  differs(attr(out, "mdist")[[1]], ref / mean(ref), tol = 1e-3)
