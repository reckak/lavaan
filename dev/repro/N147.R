# N147: two levels and ordered items: the implied covariance matrix of the
# between level is scaled to variances of 1; this is not the scale of the
# estimates.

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
est <- lavInspect(fit, "est")$cluster
sigma <- est$lambda %*% est$psi %*% t(est$lambda) + est$theta
implied <- lavInspect(fit, "implied")$cluster$cov
cat("variances, from the estimates:", diag(sigma), "\nimplied:",
    diag(implied), "\n")
differs(diag(implied)[1:2], diag(sigma)[1:2], tol = 0.01)
