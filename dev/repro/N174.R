# N174: ULS: wrong estimates, with converged = TRUE, if all the variables have small
# units (times 1e-4). The standardized loadings do not depend on common units.

d <- HolzingerSwineford1939[paste0("x", 1:6)]
std <- sapply(c(1, 1e-4), function(unit) {
  fit <- quiet(cfa("f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6", d * unit,
                   estimator = "ULS"))
  cat("converged:", lavInspect(fit, "converged"), "\n")
  s <- quiet(standardizedSolution(fit, se = FALSE))
  s$est.std[s$op == "=~"]
})
differs(std[, 2], std[, 1], tol = 1e-2)
