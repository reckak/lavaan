# N72: two-level models with ordered variables: lavInspect() with "sampstat",
# "resid", "h1" or "th_nox", and lavResiduals(), stop with an obscure error.

d <- Demo.twolevel[Demo.twolevel$cluster <= 60, ]
d$o1 <- as.integer(d$y1 > 0)
d$o2 <- as.integer(d$y2 > 0.5)
model <- "
  level: 1
    fw =~ o1 + o2 + y3
  level: 2
    fb =~ o1 + o2 + y3
"
fit <- quiet(sem(model, d, cluster = "cluster", ordered = c("o1", "o2"),
                 estimator = "WLSMV"))
inspect <- sapply(c("sampstat", "resid", "h1", "th_nox"), function(what) {
  fails(lavInspect(fit, what))
})
any(inspect, fails(lavResiduals(fit)))
