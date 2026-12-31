# N12: type = "yhat" for a chain of observed variables (x8 ~ f, x9 ~ x8): the
# predicted value of x9 is the same for all the cases. It must depend on the
# observed value of x8, or (if x8 is missing) on f.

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
x8 <- ifelse(is.na(d$x8), b["x8~1"] + b["x8~f"] * f, d$x8)
differs(lavPredict(fit, type = "yhat")[, "x9"], b["x9~1"] + b["x9~x8"] * x8)
