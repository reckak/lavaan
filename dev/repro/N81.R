# N81: sam() with sampling weights: the standard errors ignore the effect of
# the weights.

set.seed(1)
n <- 2000
x <- rnorm(n)
f <- 0.6 * x + rnorm(n)
g <- 0.5 * f - 0.4 * x + rnorm(n)
item <- function(factor, loading) loading * factor + rnorm(n)
d <- data.frame(x, x1 = item(f, 1), x2 = item(f, 0.8), x3 = item(f, 0.9),
                x4 = item(g, 1), x5 = item(g, 0.8), x6 = item(g, 0.9),
                w = exp(0.8 * rnorm(n)))
model <- "
  f =~ x1 + x2 + x3
  g =~ x4 + x5 + x6
  f ~ x
  g ~ f + x
"
se <- function(fit) sqrt(diag(vcov(fit)))[c("g~f", "g~x", "f~x")]
inflation <- function(fun, ...) {
  se(quiet(fun(model, d, sampling.weights = "w", ...))) /
    se(quiet(fun(model, d, ...)))
}
# the weights do not depend on the data: the inflation is known
expected <- sqrt(mean(d$w^2) / mean(d$w)^2)
sem_ratio <- mean(inflation(sem, estimator = "MLR"))
cat("sem:", sem_ratio, "\n")
differs(mean(inflation(sam)), expected, tol = 0.1)
