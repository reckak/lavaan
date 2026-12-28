# N10: estimator = "MML" ignores the direct effect of a covariate on an item:
# the estimate is exactly 0.

set.seed(1)
n <- 500
x <- rnorm(n)
f <- 0.5 * x + rnorm(n)
y <- 1 * (cbind(f, f, f, f + 0.8 * x) + matrix(rnorm(4 * n), n) > 0)
d <- data.frame(y, x)
names(d) <- c("u1", "u2", "u3", "u4", "x")
model <- "
  f =~ u1 + u2 + u3 + u4
  f ~ x
  u4 ~ x
"
fit <- quiet(sem(model, d, ordered = paste0("u", 1:4), estimator = "MML",
                 se = "none", test = "none", baseline = FALSE))
# the true value is 0.8
differs(coef(fit)["u4~x"], 0.8, tol = 0.3)
