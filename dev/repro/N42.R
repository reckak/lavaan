# N42: the predicted value (type = "yhat") of a covariate is its mean, instead
# of its observed value, if its variance is part of the model syntax.

d <- HolzingerSwineford1939
fit <- sem("f =~ x1 + x2 + x3 \n f ~ x4 \n x4 ~~ x4", d, meanstructure = TRUE)
differs(lavPredict(fit, type = "yhat")[, "x4"], d$x4)
