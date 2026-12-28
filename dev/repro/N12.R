# N12: type = "yhat" for a chain of observed variables (x8 ~ f, x9 ~ x8): the
# predicted value of x9 does not depend on f.

model <- "
  f =~ x1 + x2 + x3
  x8 ~ f
  x9 ~ x8
"
fit <- sem(model, HolzingerSwineford1939, meanstructure = TRUE)
b <- coef(fit)
f <- lavPredict(fit)[, "f"]
expected <- b["x9~1"] + b["x9~x8"] * (b["x8~1"] + b["x8~f"] * f)
differs(lavPredict(fit, type = "yhat")[, "x9"], expected)
