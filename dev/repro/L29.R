# L29: the Satorra-Bentler test from lavTest() after estimator = "MLR", and the
# Yuan-Bentler test if several tests are requested, have other values than the
# same test in a model with this test only.

model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6"
fit <- function(test) {
  cfa(model, HolzingerSwineford1939, estimator = "MLR", test = test)
}
mlr <- fit("yuan.bentler.mplus")
sb <- fit("satorra.bentler")
both <- quiet(fit(c("satorra.bentler", "yuan.bentler.mplus")))
value <- function(fit, test) lavInspect(fit, "test")[[test]]$stat
bug1 <- differs(lavTest(mlr, test = "satorra.bentler")$satorra.bentler$stat,
                value(sb, "satorra.bentler"), tol = 0.01)
bug2 <- differs(value(both, "yuan.bentler.mplus"),
                value(mlr, "yuan.bentler.mplus"), tol = 0.01)
any(bug1, bug2)
