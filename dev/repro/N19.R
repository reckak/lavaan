# N19: the predicted values (type = "yhat") of the indicators of a composite
# are the mean of the indicator for every case. They must be the expected
# values given the composite: here, a regression on the composite scores.

d <- HolzingerSwineford1939
fit <- sem("c1 <~ x1 + x2 + x3 \n x4 + x5 ~ c1", d, meanstructure = TRUE)
score <- lavPredict(fit)[, "c1"]
yhat <- lavPredict(fit, type = "yhat")
differs(yhat[, "x1"], fitted(lm(x1 ~ score, d)))
