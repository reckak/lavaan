# L10: two-level model with a within covariate: adding a constant to the
# covariate changes the scores of level 2.

d <- Demo.twolevel[1:800, ]
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
"
fits <- lapply(c(0, 5), function(shift) {
  d$x1 <- d$x1 + shift
  sem(model, d, cluster = "cluster", se = "none", test = "none",
      baseline = FALSE)
})
s <- lapply(fits, lavPredict, level = 2)
differs(s[[2]], s[[1]], tol = 0.01)
