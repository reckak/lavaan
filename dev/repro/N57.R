# N57: wrong estimates of a two-level model with fixed.x = TRUE (the default),
# if a covariate of level 2 is a dependent variable at level 1 (x ~ z). They
# must be the same as with fixed.x = FALSE.

set.seed(1)
cl <- rep(1:100, each = 5)
z <- rnorm(500, 4)
x_b <- rnorm(100)
x <- x_b[cl] + 0.6 * z + rnorm(500)
f <- 0.5 * x + rnorm(500) + rnorm(100, 0, 0.5)[cl]
d <- data.frame(cl, z, x, y1 = f + rnorm(500), y2 = f + rnorm(500),
                y3 = f + rnorm(500))
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x
    x ~ z
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ x
"
est <- sapply(c(TRUE, FALSE), function(fixed_x) {
  fit <- quiet(sem(model, d, cluster = "cl", fixed.x = fixed_x, se = "none"))
  c(coef(fit)["x~z"], fitMeasures(fit, "chisq"))
})
differs(est[, 1], est[, 2], tol = 0.05, label = "x ~ z, chi-square")
