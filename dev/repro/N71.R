# N71: two-level models: lavInspect(, "ugamma") and the "satorra.2000"
# difference test combine matrices with different scales (cases, clusters).

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1 + b*x2
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
fit1 <- sem(model, Demo.twolevel, cluster = "cluster", estimator = "MLR",
            conditional.x = FALSE)
fit0 <- sem(paste(model, "\n b == 0"), Demo.twolevel, cluster = "cluster",
            estimator = "MLR", conditional.x = FALSE)
test <- sapply(c("satorra.2000", "satorra.bentler.2001"), function(method) {
  lavTestLRT(fit1, fit0, method = method)[2, "Chisq diff"]
})
# the two methods are asymptotically equivalent
differs(test[1] / test[2], 1, tol = 0.3)
