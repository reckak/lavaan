# N83: lavInspect(, "cov.all"): the covariances of ordered items with the
# factors are not rescaled if the scaling factors (delta) are not 1.

set.seed(1)
n <- 1000
g <- rep(1:2, n / 2)
f <- rnorm(n, 0, g)
d <- as.data.frame(lapply(c(1, 0.8, 0.9), function(l) {
  findInterval(l * f + rnorm(n), c(-1, 0, 1))
}))
names(d) <- c("u1", "u2", "u3")
d$g <- g
fit <- quiet(cfa("f =~ u1 + u2 + u3", d, ordered = TRUE, group = "g",
                 group.equal = c("loadings", "thresholds")))
est <- lavInspect(fit, "est")[[2]]
cov_all <- lavInspect(fit, "cov.all")[[2]]
differs(cov_all[1:3, "f"], est$delta[, 1] * est$lambda[, 1] * est$psi[1, 1])
