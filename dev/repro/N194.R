# N194: an inequality constraint for one parameter (a > 1) is lost if the variables are
# rescaled internally (rescale_data = "auto", badly scaled variables). A loading does not
# depend on common units, so the constraint must hold in the same way.

d <- HolzingerSwineford1939[paste0("x", 1:6)]
model <- "f =~ x1 + a*x2 + x3 \n g =~ x4 + x5 + x6 \n a > 1"
a <- sapply(c(1, 1000), function(unit) {
  fit <- suppressMessages(quiet(cfa(model, d * unit)))
  cat("converged:", lavInspect(fit, "converged"), "\n")
  coef(fit)[["a"]]
})
differs(a[2], a[1], tol = 0.01)
