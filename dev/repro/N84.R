# N84: two-level models: if the variables are written in another order than
# lavaan uses (y2 + y1 ~ w1), a covariance in the syntax is added once more.

model <- "
  level: 1
    y1 ~ x1
    y2 ~ x1
  level: 2
    y2 + y1 ~ w1
"
# sem() already adds the covariance y1 ~~ y2 by default
npar <- sapply(c(model, paste(model, "y1 ~~ y2")), function(m) {
  lavInspect(quiet(sem(m, Demo.twolevel, cluster = "cluster",
                       do.fit = FALSE)), "npar")
})
differs(npar[2], npar[1])
