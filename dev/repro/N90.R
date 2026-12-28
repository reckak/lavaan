# N90: PML: the test statistic for ordered data with a covariate is computed
# as if the covariate has no effect in the saturated model.

set.seed(1)
n <- 400
x <- rnorm(n)
f <- x + rnorm(n)
d <- as.data.frame(lapply(c(1, 0.8, 1.2, 0.9), function(l) {
  findInterval(l * f + rnorm(n), c(-0.7, 0.6)) + 1L
}))
names(d) <- paste0("u", 1:4)
d$x <- x
test <- sapply(c(0, 2), function(shift) {
  fit <- quiet(sem("f =~ u1 + u2 + u3 + u4 \n f ~ x", ordered = names(d)[1:4],
                   transform(d, x = x + shift), estimator = "PML"))
  unlist(lavInspect(fit, "test")$mean.var.adjusted[c("stat", "df")])
})
# the test does not depend on the origin of the covariate
differs(test[, 2], test[, 1], tol = 0.05)
