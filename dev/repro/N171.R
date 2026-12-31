# N171: lavTestLRT(method = "satorra.bentler.2010") with MLR: the test depends on how
# the models are written, also if both have the same parameters, and can be negative.

test <- function(h1, h0) {
  fit <- function(m) cfa(m, HolzingerSwineford1939, estimator = "MLR", group = "school")
  quiet(lavTestLRT(fit(h1), fit(h0), method = "satorra.bentler.2010"))[2, "Chisq diff"]
}
h0 <- "f =~ x1 + 1*x2 + x3 + x4 + x5"
marker <- test("f =~ x1 + x2 + x3 + x4 + x5", h0)
variance <- test("f =~ NA*x1 + x2 + x3 + x4 + x5 \n f ~~ 1*f", h0)
differs(marker, variance, tol = 1e-2)
