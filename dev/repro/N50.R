# N50: wrong ML (Bartlett) scores for a missing covariate that also has a direct
# effect on an observed variable (f ~ x4; x5 ~ f + x4). The scores do not use
# the distribution of the factor, so for these cases x4 is only a part of the
# residual of x5.

d <- HolzingerSwineford1939
d$x4[1:50] <- NA
fit <- sem("f =~ x1 + x2 + x3 \n f ~ x4 \n x5 ~ f + x4", d, missing = "ml",
           fixed.x = FALSE)
est <- lavInspect(fit, "est")
items <- c("x1", "x2", "x3")
slope <- est$beta["x5", "x4"]
loadings <- c(est$lambda[items, "f"], est$beta["x5", "f"])
means <- c(est$nu[items, 1],
           est$alpha["x5", 1] + slope * est$alpha["x4", 1])
theta <- c(diag(est$theta)[items],
           est$psi["x5", "x5"] + slope^2 * est$psi["x4", "x4"])
dev <- t(d[1:50, c(items, "x5")]) - means
weights <- loadings / theta
differs(lavPredict(fit, method = "ML")[1:50, "f"],
        colSums(weights * dev) / sum(weights * loadings))
