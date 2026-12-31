# N15: type = "fy" for a chain of observed variables (x8 ~ f, x9 ~ x8): if x8 is
# missing, its predicted value is used, but the variance of x9 does not include
# the residual variance of x8.

model <- "
  f =~ x1 + x2 + x3
  x8 ~ f
  x9 ~ x8
"
d <- HolzingerSwineford1939
d$x8[1:100] <- NA
fit <- sem(model, d, missing = "ml")
b <- coef(fit)
f <- lavPredict(fit)[, "f"]
no8 <- is.na(d$x8)
x8 <- ifelse(no8, b["x8~1"] + b["x8~f"] * f, d$x8)
mean <- b["x9~1"] + b["x9~x8"] * x8
variance <- b["x9~~x9"] + no8 * b["x9~x8"]^2 * b["x8~~x8"]
differs(lavPredict(fit, type = "fy")[, "x9"], dnorm(d$x9, mean, sqrt(variance)))
