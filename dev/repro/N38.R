# N38: lavPredict(mdist = TRUE) stops with "non-conformable arguments" for the
# regression of an ordered variable, with conditional.x = TRUE (the default).

d <- HolzingerSwineford1939
d$x4 <- cut(d$x4, 3, labels = FALSE)
fit <- sem("x4 ~ x1 + x2", d, ordered = "x4")
any(sapply(c("lv", "yhat"), function(type) {
  fails(quiet(lavPredict(fit, type = type, mdist = TRUE)))
}))
