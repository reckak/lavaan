# L8: conditional.x = TRUE, ordered items: the direct effect of a covariate on
# an item is ignored by lavPredict().

set.seed(1)
d <- data.frame(y1 = sample(rep(1:2, 50)), y2 = sample(rep(1:2, 50)),
                y3 = sample(rep(1:2, 50)), x = rnorm(100))
model <- "
  f =~ 0.8*y1 + 0.7*y2 + 0.6*y3
  f ~~ 1*f
  y3 ~ 0.9*x
  y1 | 0*t1; y2 | 0*t1; y3 | 0*t1
"
fit <- quiet(sem(model, d, ordered = c("y1", "y2", "y3"), do.fit = FALSE,
                 conditional.x = TRUE, parameterization = "theta"))

# minus the log posterior density of the factor (the residual variances are 1)
posterior <- function(f, y, x) {
  mean <- c(0.8 * f, 0.7 * f, 0.6 * f + 0.9 * x)
  f^2 / 2 - sum(pnorm(ifelse(y == 2, mean, -mean), log.p = TRUE))
}
expected <- sapply(1:20, function(i) {
  optimize(posterior, c(-5, 5), y = unlist(d[i, 1:3]), x = d$x[i])$minimum
})
differs(lavPredict(fit)[1:20], expected, tol = 0.02)
