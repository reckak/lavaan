# L11: ordered items with a residual correlation below -0.925: the probability
# of a pair of answers is NaN if one of them is the highest or lowest category.

set.seed(1)
d <- data.frame(y1 = sample(rep(1:2, 50)), y2 = sample(rep(1:2, 50)),
                y3 = sample(rep(1:2, 50)))
rho <- -0.97
model <- "
  f =~ 0.8*y1 + 0.8*y2 + 0.6*y3
  f ~~ 1*f
  y1 ~~ -0.97*y2
  y1 | 0*t1; y2 | 0.2*t1; y3 | 0*t1
"
fit <- quiet(cfa(model, d, ordered = TRUE, do.fit = FALSE,
                 parameterization = "theta"))

# minus the log posterior density of the factor, for y = (2, 2, 1) and (2, 1, 1)
posterior <- function(f, y2) {
  pair <- integrate(function(e) {
    z <- (0.8 * f + rho * e - 0.2) / sqrt(1 - rho^2)
    dnorm(e) * pnorm(if (y2 == 2) z else -z)
  }, -0.8 * f, 8, rel.tol = 1e-9)$value
  f^2 / 2 - log(pair) - pnorm(-0.6 * f, log.p = TRUE)
}
expected <- sapply(2:1, function(y2) {
  optimize(posterior, c(-3, 3), y2 = y2, tol = 1e-6)$minimum
})
new <- data.frame(y1 = 2, y2 = 2:1, y3 = 1)
differs(lavPredict(fit, newdata = new), expected, tol = 0.01)
