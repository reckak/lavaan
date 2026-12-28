# N25: two-level models with conditional.x = TRUE and a covariate at both
# levels: wrong estimates, because the means and variances of the covariates
# are mixed up (fb ~ w1 + x1).

d <- Demo.twolevel
d$w1 <- 5 + d$w1
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1 + x1
"
fits <- lapply(c(FALSE, TRUE), function(cond_x) {
  quiet(sem(model, d, cluster = "cluster", conditional.x = cond_x,
            se = "none", test = "none", baseline = FALSE))
})
par <- names(coef(fits[[1]]))
differs(coef(fits[[2]])[par], coef(fits[[1]]), tol = 0.01)
