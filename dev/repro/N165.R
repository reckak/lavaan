# N165: the z values of lavResiduals() depend on the units of the variables if
# these differ by a factor of 100: the generalized inverse of the information
# matrix drops small eigenvalues.

d <- HolzingerSwineford1939[paste0("x", 1:6)]
other <- as.data.frame(t(t(d) * c(0.1, 1, 10, 0.1, 1, 10)))
z <- lapply(list(d, other), function(data) {
  fit <- quiet(cfa("f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6", data))
  lavResiduals(fit)$cov.z
})
cat("z of x1 and x2:", z[[1]]["x2", "x1"], z[[2]]["x2", "x1"], "\n")
differs(z[[1]], z[[2]], tol = 0.01)
