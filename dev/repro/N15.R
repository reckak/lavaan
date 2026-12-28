# N15: type = "fy" for a chain of observed variables (x8 ~ f, x9 ~ x8): the
# variance of x9, given f, does not include the residual variance of x8.

model <- "
  f =~ x1 + x2 + x3
  x8 ~ f
  x9 ~ x8
"
d <- HolzingerSwineford1939
fit <- sem(model, d, meanstructure = TRUE)
b <- coef(fit)
f <- lavPredict(fit)[, "f"]
mean <- b["x9~1"] + b["x9~x8"] * (b["x8~1"] + b["x8~f"] * f)
variance <- b["x9~~x9"] + b["x9~x8"]^2 * b["x8~~x8"]
differs(lavPredict(fit, type = "fy")[, "x9"], dnorm(d$x9, mean, sqrt(variance)))
