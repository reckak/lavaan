# N181: two levels, fixed.x = TRUE: x is a covariate at the within level, but a
# dependent variable at the between level. The within variance of x is kept fixed
# at its estimate in the saturated model, although this estimate depends on the
# model for the between level. The log-likelihood must be the maximum, as with
# fixed.x = FALSE.

set.seed(12)
j <- rep(1:60, rep(c(2, 4, 9), 20))
n <- length(j)
w <- rnorm(60)
x_b <- 0.5 * w + rnorm(60)
x_w <- rnorm(n)
f <- 0.5 * x_w + rnorm(n) + (0.4 * w + 0.5 * x_b + rnorm(60, 0, 0.6))[j]
d <- data.frame(j, w = w[j], x = x_b[j] + x_w)
for (i in 1:3) d[[paste0("y", i)]] <- f + rnorm(n)
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w
    x ~ w
"
fit <- lapply(c(TRUE, FALSE), function(fixed_x) {
  quiet(sem(model, d, cluster = "j", fixed.x = fixed_x))
})
par <- c("x~w.l2", "x~~x.l2")
differs(coef(fit[[1]])[par], coef(fit[[2]])[par], 1e-3) ||
  differs(sqrt(diag(vcov(fit[[1]])))[par], sqrt(diag(vcov(fit[[2]])))[par],
          1e-3)
