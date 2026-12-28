# N31: a chain of composites (c2 ~ c1; c3 ~ c2): the mean and the scores of the
# third composite are shifted. The mean must be the weighted sum of the means
# of the indicators.

d <- HolzingerSwineford1939
model <- "
  c1 <~ x1 + x2 + x3
  c2 <~ x4 + x5 + x6
  c3 <~ x7 + x8 + x9
  c2 ~ c1
  c3 ~ c2
"
fit <- sem(model, d, meanstructure = TRUE)
weights <- lavInspect(fit, "est")$wmat[c("x7", "x8", "x9"), "c3"]
ref <- sum(weights * colMeans(d[c("x7", "x8", "x9")]))
a <- differs(lavInspect(fit, "mean.lv")["c3"], ref, tol = 1e-3, "mean.lv")
b <- differs(mean(lavPredict(fit)[, "c3"]), ref, tol = 1e-3, "scores")
any(a, b)
