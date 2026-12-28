# L24: the residual covariance of an observed dependent variable and a factor
# (x9 ~~ f2, added by sem()) is ignored: the scores of f2 are wrong.

model <- "
  f1 =~ x1 + x2 + x3
  f2 =~ x4 + x5 + x6
  f2 ~ f1
  x9 ~ f1
"
d <- HolzingerSwineford1939
fit <- sem(model, d, meanstructure = TRUE)

# the expected value of f2, given the data, for the model-implied (normal)
# distribution of the data and f2
est <- lavInspect(fit, "est")
total <- solve(diag(nrow(est$beta)) - est$beta)
v <- total %*% est$psi %*% t(total) # f1, f2 and x9
sigma <- unclass(fitted(fit)$cov)
cov_f2 <- (est$lambda %*% v)[, rownames(est$psi) == "f2"]
y <- scale(d[rownames(sigma)], scale = FALSE)
mean_f2 <- (total %*% est$alpha)[rownames(est$psi) == "f2"]
expected <- mean_f2 + y %*% solve(sigma, cov_f2)
differs(lavPredict(fit)[, "f2"], expected, tol = 1e-3)
