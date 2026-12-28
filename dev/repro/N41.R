# N41: the standard errors of the factor scores are NA if the variances of the
# indicators are very small (units of 1/10000).

d <- HolzingerSwineford1939
small <- d
small[c("x1", "x2", "x3")] <- 1e-4 * d[c("x1", "x2", "x3")]
se <- sapply(list(d, small), function(data) {
  fit <- cfa("f =~ x1 + x2 + x3", data)
  attr(lavPredict(fit, se = "standard"), "se")[[1]][1]
})
differs(1e4 * se[2], se[1])
