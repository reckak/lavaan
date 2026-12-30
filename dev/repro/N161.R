# N161: two levels with ordered items, conditional.x = FALSE and a random
# covariate with a mean: the implied thresholds ignore this mean.

d <- Demo.twolevel[Demo.twolevel$cluster <= 80, ]
d$o1 <- as.integer(d$y1 > 0)
d$o2 <- as.integer(d$y2 > 0.5)
d$x <- d$x1 + 2
model <- "
  level: 1
    fw =~ o1 + o2 + y3
    fw ~ x
  level: 2
    fb =~ o1 + o2 + y3
"
th <- sapply(c("x1", "x"), function(x) {
  fit <- quiet(sem(sub("~ x\n", paste("~", x, "\n"), model), d,
                   cluster = "cluster", ordered = c("o1", "o2"),
                   estimator = "WLSMV", conditional.x = FALSE,
                   fixed.x = FALSE))
  implied <- lavInspect(fit, "implied")
  implied[[2]]$th[1] + implied[[1]]$th[1]
})
# adding a constant to the covariate does not change the proportions
print(th)
differs(th[1], th[2], tol = 0.01)
