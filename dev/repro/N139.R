# N139: the z values of lavResiduals() depend on the units of the variables if
# these are large.

d <- HolzingerSwineford1939[paste0("x", 1:4)]
z <- lapply(c(1, 1e4), function(unit) {
  fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d * unit, meanstructure = TRUE))
  lavResiduals(fit)$cov.z
})
cat("z of x1 and x2:", z[[1]]["x2", "x1"], z[[2]]["x2", "x1"], "\n")
differs(z[[2]], z[[1]], tol = 0.01)
