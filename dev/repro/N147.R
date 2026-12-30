# N147: two levels and ordered items: the implied moments of the between level
# are scaled to variances of 1. The scale of the statistics is another one: the
# WITHIN variances of the latent responses are 1.

d <- Demo.twolevel[Demo.twolevel$cluster <= 60, ]
d$o1 <- as.integer(d$y1 > 0)
d$o2 <- as.integer(d$y2 > 0.5)
model <- "
  level: 1
    fw =~ o1 + o2 + y3
  level: 2
    fb =~ o1 + o2 + y3
"
fit <- quiet(sem(model, d, cluster = "cluster", ordered = c("o1", "o2"),
                 estimator = "WLSMV"))
# from the estimates (theta parameterization)
sigma <- lapply(lavInspect(fit, "est"), function(m) {
  m$lambda %*% m$psi %*% t(m$lambda) + m$theta
})
scale <- 1 / sqrt(diag(sigma$within))
scale["y3"] <- 1
own <- sigma$cluster * outer(scale, scale)
implied <- lavInspect(fit, "implied")$cluster$cov
# the model is just identified: these are the sample statistics
sample <- lavInspect(fit, "sampstat")$cluster$cov
cat("variances, from the estimates:", diag(own), "\nsample:", diag(sample),
    "\nimplied:", diag(implied), "\n")
stopifnot(!differs(own, sample, tol = 1e-04))
differs(implied, own, tol = 1e-04)
