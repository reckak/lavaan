# L23: type = "yhat" with an observed dependent variable (x9 ~ f2): the
# regression f2 ~ f1 is added to the predicted values of the items of f2,
# although the score of f2 already contains it.

model <- "
  f1 =~ x1 + x2 + x3
  f2 =~ x4 + x5 + x6
  f2 ~ f1
  x9 ~ f2
"
fit <- sem(model, HolzingerSwineford1939, meanstructure = TRUE)
est <- lavInspect(fit, "est")
# x5 = intercept + loading * f2
expected <- est$nu["x5", 1] + est$lambda["x5", "f2"] * lavPredict(fit)[, "f2"]
differs(lavPredict(fit, type = "yhat")[, "x5"], expected)
