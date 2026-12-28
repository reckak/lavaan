# N55: estimator = "MML" with two correlated latent variables often fails (the
# starting values are returned), because their covariance matrix is not kept
# positive definite during the optimization. Here, with a single attempt of the
# optimizer and a small number of nodes, to save time.

set.seed(2)
n <- 200
f1 <- rnorm(n)
f2 <- 0.7 * f1 + sqrt(1 - 0.7^2) * rnorm(n)
d <- as.data.frame(lapply(1:6, function(j) {
  as.integer((if (j <= 3) f1 else f2) + rnorm(n) > 0)
}))
names(d) <- paste0("u", 1:6)
messages <- utils::capture.output(
  fit <- quiet(cfa("f1 =~ u1 + u2 + u3; f2 =~ u4 + u5 + u6", d, ordered = TRUE,
                   estimator = "MML", se = "none", integration.ngh = 7,
                   optim.attempts = 1))
)
cat("converged:", lavInspect(fit, "converged"),
    "f1~~f2:", coef(fit)["f1~~f2"], "\n")
!lavInspect(fit, "converged") && coef(fit)["f1~~f2"] == 0
