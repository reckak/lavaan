# N176: lavTestLRT(method = "satorra.bentler.2010") with a saturated larger model: the
# test is not scaled. The scaling factor of H1 is not needed (it has no degrees of
# freedom): the difference is the scaled test of the smaller model.

d <- HolzingerSwineford1939
h1 <- cfa("f =~ x1 + x2 + x3", d, estimator = "MLM")
h0 <- cfa("f =~ x1 + a*x2 + a*x3", d, estimator = "MLM")
test <- quiet(lavTestLRT(h1, h0, method = "satorra.bentler.2010"))
differs(test[2, "Chisq diff"], fitMeasures(h0, "chisq.scaled"), tol = 1e-3)
