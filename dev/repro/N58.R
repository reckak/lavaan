# N58: lavPredict(transform = TRUE) in a model with a covariate: the scores
# depend on whether the variance of the covariate is part of the syntax,
# although it is the same model.

model <- "f =~ x1 + x2 + x3 \n f ~ x4"
scores <- lapply(c("", "\n x4 ~~ x4"), function(extra) {
  fit <- sem(paste(model, extra), HolzingerSwineford1939)
  lavPredict(fit, transform = TRUE)
})
differs(scores[[2]], scores[[1]], tol = 1e-3)
