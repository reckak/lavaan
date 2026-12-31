# N195: two levels, fixed.x = TRUE: a covariate with a variance below 0.001 (for example a
# proportion) gets the variance 0.001 in the model. The chi-square statistic does not
# depend on the units of a covariate.

model <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 + x2
          level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
chisq <- sapply(c(1, 0.02), function(unit) {
  d <- Demo.twolevel
  d$x1 <- d$x1 * unit
  fit <- quiet(sem(model, d, cluster = "cluster"))
  lavInspect(fit, "test")[[1]]$stat
})
differs(chisq[2], chisq[1], tol = 0.01)
