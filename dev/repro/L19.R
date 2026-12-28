# L19: mdist = TRUE stops with an error, or gives wrong distances, for a model
# with a covariate or a second-order factor.

mdist <- function(fit) {
  tryCatch(attr(lavPredict(fit, mdist = TRUE), "mdist")[[1]],
           error = conditionMessage)
}
d <- HolzingerSwineford1939
# one factor: the squared distance from the mean, divided by the variance of
# the score
fit <- sem("f =~ x1 + x2 + x3 \n f ~ ageyr", d)
s <- lavPredict(fit, se = "standard")
variance <- lavInspect(fit, "cov.lv")[1] - attr(s, "se")[[1]][1]^2
expected <- (as.numeric(s) - mean(s))^2 / variance
# with three factors, the second-order model is the same as a CFA
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f3 =~ x7 + x8 + x9"
cfa1 <- cfa(model, d)
cfa2 <- cfa(paste(model, "\n h =~ f1 + f2 + f3"), d)

covariate <- mdist(fit)
second_order <- mdist(cfa2)
if (is.character(covariate) || is.character(second_order)) {
  print(c(covariate[1], second_order[1]))
  TRUE
} else {
  any(differs(covariate, expected, tol = 0.01),
      differs(second_order, mdist(cfa1), tol = 0.01))
}
