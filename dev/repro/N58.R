# N58: lavPredict(transform = TRUE) in a model with a covariate: the scores
# depend on the way the same model is written: with the variance of the covariate
# in the syntax, or with conditional.x = TRUE.

model <- "f =~ x1 + x2 + x3 \n f ~ x4"
scores <- function(extra = "", ...) {
  fit <- sem(paste(model, extra), HolzingerSwineford1939, ...)
  lavPredict(fit, transform = TRUE)
}
syntax <- differs(scores("\n x4 ~~ x4"), scores(), tol = 1e-3)
condx <- differs(scores(conditional.x = TRUE), scores(), tol = 1e-3)
syntax || condx
