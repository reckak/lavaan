# N101: missing = "ml" and covariates with very small units: the
# model-implied covariances of the fixed covariates are zero.

d <- HolzingerSwineford1939
units <- c(x1 = 1e-5, x2 = 1e-5, x3 = 1e-5)
for (v in names(units)) d[[v]] <- units[v] * d[[v]]
d$x4[1:20] <- NA
fit <- quiet(sem("f =~ x4 + x5 + x6 \n f ~ x1 + x2 + x3", d,
                 missing = "ml"))
v <- names(units)
# there are no missing values in the covariates
differs(cov2cor(unclass(fitted(fit)$cov)[v, v]), cor(d[v]), tol = 0.001)
