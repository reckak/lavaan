# N66: lavInspect() stops with an obscure message for two-level models with
# conditional.x = TRUE ("gamma", "sampstat.nacov", "wls.obs").

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
fit <- sem(model, Demo.twolevel, cluster = "cluster", conditional.x = TRUE)
any(sapply(c("gamma", "sampstat.nacov", "wls.obs"), function(what) {
  fails(lavInspect(fit, what))
}))
