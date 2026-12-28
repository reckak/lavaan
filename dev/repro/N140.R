# N140: missing = "ml", two strongly related items that are never observed
# together: the saturated model does not reach its maximum, and the chi-square
# is 0.

set.seed(1)
n <- 200
f <- rnorm(n)
y <- sapply(c(y1 = 0.97, y2 = 0.97, y3 = 0.95, y4 = 0.96), function(l) {
  l * f + sqrt(1 - l^2) * rnorm(n)
})
y[1:100, "y1"] <- NA
y[101:200, "y2"] <- NA
fit <- quiet(cfa("f =~ y1 + y2 + y3 + y4", as.data.frame(y), missing = "ml"))
# the saturated model can not be worse than the model
logl <- fitMeasures(fit, c("logl", "unrestricted.logl"))
cat("model, saturated model:", logl, "\n")
logl[[1]] > logl[[2]]
