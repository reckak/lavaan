# N45: a model with a composite is not fitted correctly if the indicators have
# very small or very large units: the chi-square must not depend on the units.

chisq <- sapply(c(1, 1e-5), function(units) {
  d <- HolzingerSwineford1939
  d[c("x1", "x2", "x3")] <- units * d[c("x1", "x2", "x3")]
  fit <- quiet(sem("c1 <~ x1 + x2 + x3 \n x4 + x5 + x6 ~ c1", d,
                   meanstructure = TRUE))
  cat("converged:", lavInspect(fit, "converged"), "\n")
  fitMeasures(fit, "chisq")
})
differs(chisq[2], chisq[1], tol = 1e-3)
