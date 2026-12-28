# N14: method = "ML", type = "yhat": if the score of one factor is NA, the
# predicted values of the items of the other factors are NA too.

model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6"
d <- HolzingerSwineford1939
d[1, c("x1", "x2", "x3")] <- NA
fit <- cfa(model, d, missing = "ml")
est <- lavInspect(fit, "est")
f2 <- lavPredict(fit, method = "ML")[1, "f2"]
expected <- est$nu["x5", 1] + est$lambda["x5", "f2"] * f2
differs(lavPredict(fit, method = "ML", type = "yhat")[1, "x5"], expected)
