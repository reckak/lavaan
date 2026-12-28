# N146: missing = "ml" and two items that are never observed together: their
# covariance is not identified, but it is counted in the degrees of freedom.

d <- HolzingerSwineford1939
d$x1[1:150] <- NA
d$x2[151:301] <- NA
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, missing = "ml"))
# 10 variances and covariances, one of them without information; 8 parameters
differs(fitMeasures(fit, "df"), 1)
