# N89: two-level models with one saturated level: this level is fixed at the
# values of the saturated model, which is not the maximum of the likelihood.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    y1 ~~ 0.5*y1
  level: 2
    y1 ~~ y1 + y2 + y3
    y2 ~~ y2 + y3
    y3 ~~ y3
"
d <- Demo.twolevel[Demo.twolevel$cluster <= 60, ]
chisq <- sapply(c(TRUE, FALSE), function(fixed) {
  fitMeasures(quiet(sem(model, d, cluster = "cluster",
                        optim.fix.saturated = fixed)), "chisq")
})
# the default must reach the same minimum as the estimation of all parameters
differs(chisq[1], chisq[2], tol = 0.01)
