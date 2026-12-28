# N47: a two-level model with conditional.x = TRUE and estimator = "MLR" stops
# with "subscript out of bounds". The standard errors must be the same as those
# with conditional.x = FALSE.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
se <- function(cond_x) {
  fit <- sem(model, Demo.twolevel, cluster = "cluster", estimator = "MLR",
             conditional.x = cond_x)
  sqrt(diag(vcov(fit)))[c("fw~x1", "fb~w1.l2", "fb=~y2.l2")]
}
fails(got <- se(TRUE)) || differs(got, se(FALSE), tol = 1e-3)
