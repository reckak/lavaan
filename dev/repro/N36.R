# N36: lavPredict(mdist = TRUE) stops with an obscure message for type = "fy",
# and in models that only have covariances. Either a result or a clear message
# is fine.

d <- HolzingerSwineford1939
fit <- cfa("f =~ x1 + x2 + x3", d)
fit_cov <- sem("x1 ~~ x2 + x3", d)
obscure <- function(expr) fails(expr, "not found|requires numeric")
a <- obscure(lavPredict(fit, type = "fy", mdist = TRUE))
b <- obscure(lavPredict(fit_cov, type = "lv", mdist = TRUE))
c <- obscure(lavPredict(fit_cov, type = "resid", mdist = TRUE))
any(a, b, c)
