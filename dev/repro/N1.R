# N1: type = "yhat": the effect of a covariate on an observed dependent
# variable (x9 ~ f + ageyr) is ignored if conditional.x = FALSE.

d <- HolzingerSwineford1939
fit <- sem("f =~ x1 + x2 + x3 \n x9 ~ f + ageyr", d, meanstructure = TRUE)
b <- coef(fit)
expected <- b["x9~1"] + b["x9~f"] * lavPredict(fit)[, "f"] +
  b["x9~ageyr"] * d$ageyr
differs(lavPredict(fit, type = "yhat")[, "x9"], expected)
