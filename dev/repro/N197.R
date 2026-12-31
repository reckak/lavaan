# N197: two levels, variables with small units (times 0.001): the standard errors are wrong
# or NA (with warnings about the Hessian). They must be those of the original data, times
# the units.

model <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 + x2
          level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
d <- Demo.twolevel
v <- c("y1", "y2", "y3", "x1", "x2", "w1")
z <- sapply(c(1, 0.001), function(unit) {
  d[v] <- d[v] * unit
  pt <- parTable(quiet(sem(model, d, cluster = "cluster")))
  pt <- pt[pt$free > 0 & pt$op %in% c("=~", "~"), ]
  pt$se # loadings and slopes do not depend on common units
})
differs(z[, 2], z[, 1], tol = 1e-3)
