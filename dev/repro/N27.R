# N27: estimator = "MML": logLik() (and so AIC() and BIC()) treats the category
# codes as continuous data. It must be the marginal likelihood: the integral
# over the latent variable.

set.seed(1)
n <- 400
f <- rnorm(n)
d <- as.data.frame(lapply(1:3, function(j) as.integer(f + rnorm(n) > 0)))
names(d) <- c("u1", "u2", "u3")
fit <- cfa("f =~ u1 + u2 + u3", d, ordered = TRUE, estimator = "MML",
           se = "none")
est <- lavInspect(fit, "est")
prob <- apply(d, 1, function(y) {
  integrate(function(eta) {
    p <- dnorm(eta, 0, sqrt(est$psi[1]))
    for (j in 1:3) {
      p1 <- pnorm(est$lambda[j] * eta - est$tau[j])
      p <- p * (if (y[j] == 1) p1 else 1 - p1)
    }
    p
  }, -10, 10)$value
})
differs(logLik(fit), sum(log(prob)), tol = 0.05)
