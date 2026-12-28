# N34: the reliability of the factor scores (rel = TRUE) is conditional on the
# covariates if conditional.x = TRUE, and marginal if conditional.x = FALSE. It
# must be the same (marginal) value.

model <- "f =~ x1 + x2 + x3 \n f ~ x4 + x5 + x6"
rel <- sapply(c(TRUE, FALSE), function(cond_x) {
  fit <- sem(model, HolzingerSwineford1939, conditional.x = cond_x)
  attr(lavPredict(fit, rel = TRUE), "rel")[[1]][1]
})
differs(rel[1], rel[2], tol = 1e-3)
