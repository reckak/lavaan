# N172: two levels: wrong estimates, with converged = TRUE, if all the variables have
# large units (times 100). The test statistic does not depend on the units.

model <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 + x2
          level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
d <- Demo.twolevel
v <- c("y1", "y2", "y3", "x1", "x2", "w1")
chisq <- sapply(c(1, 100), function(unit) {
  d[v] <- d[v] * unit
  fit <- quiet(sem(model, d, cluster = "cluster"))
  cat("converged:", lavInspect(fit, "converged"), "\n")
  lavInspect(fit, "test")[[1]]$stat
})
differs(chisq[2], chisq[1], tol = 0.01)
