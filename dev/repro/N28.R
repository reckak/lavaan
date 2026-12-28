# N28: estimator = "MML" with a covariate often reports that the model did not
# converge, because the gradient of the total loglikelihood is compared with a
# limit (0.001) for a function that is divided by N.

set.seed(3)
n <- 400
x <- rnorm(n)
f <- 0.5 * x + rnorm(n)
items <- c("u1", "u2", "u3")
d <- as.data.frame(lapply(1:3, function(j) {
  findInterval(f + rnorm(n), c(-0.7, 0.6)) + 1L
}))
names(d) <- items
d$x <- x
fit <- quiet(sem("f =~ u1 + u2 + u3; f ~ x", d, ordered = items,
                 estimator = "MML", se = "none", optim.attempts = 1))
gradient <- max(abs(lavInspect(fit, "optim")$dx)) / n
cat("converged:", lavInspect(fit, "converged"),
    "gradient / N:", signif(gradient, 2), "\n")
!lavInspect(fit, "converged") && gradient < 1e-5
