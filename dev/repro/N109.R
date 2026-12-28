# N109: two levels, fixed.x = TRUE, x at both levels: the log-likelihood
# contains the density of x, but not that of the covariates of one level (and
# the parameters of the distribution of x are not counted in npar)
set.seed(1)
id <- rep(1:60, each = 5)
x <- rnorm(60)[id] + rnorm(300)
u <- rnorm(60)[id]
f <- 0.5 * x + u + rnorm(300)
d <- data.frame(id, x, y1 = f + rnorm(300), y2 = f + rnorm(300),
                y3 = f + rnorm(300))
model <- "level: 1\n f =~ y1 + y2 + y3\n f ~ x
          level: 2\n g =~ y1 + y2 + y3\n g ~ x"
fit <- quiet(sem(model, d, cluster = "id"))
# x as an additional independent variable: the log-likelihood of y given x does
# not change if x is measured in other units
d$x <- 10 * d$x
fit10 <- quiet(sem(model, d, cluster = "id"))
differs(as.numeric(logLik(fit)), as.numeric(logLik(fit10)), 0.01)
