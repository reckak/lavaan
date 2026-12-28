# N16: lavPredict() stops with "non-conformable arguments" for a two-level
# model with conditional.x = TRUE. The scores must be the same as those with
# conditional.x = FALSE.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
fits <- lapply(c(FALSE, TRUE), function(cond_x) {
  sem(model, Demo.twolevel, cluster = "cluster", conditional.x = cond_x)
})
ref <- lavPredict(fits[[1]], level = 2)
fails(scores <- lavPredict(fits[[2]], level = 2)) ||
  differs(scores, ref, tol = 1e-3)
