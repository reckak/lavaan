# N115: missing = "ml" with sampling weights: the weights of the cases without
# any observed item were included in N, and the estimates were wrong, also if
# all the weights are 1.

d <- HolzingerSwineford1939
d$w <- 1
d[30, c("x1", "x2", "x3")] <- NA
d$x1[1:20] <- NA
est <- lapply(list(NULL, "w"), function(weights) {
  coef(quiet(cfa("f =~ x1 + x2 + x3", d, missing = "ml",
                 sampling.weights = weights)))
})
differs(est[[2]], est[[1]], tol = 1e-3)
