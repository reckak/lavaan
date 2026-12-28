# N78: missing = "ml" with clusters: the "satorra.2000" difference test (and
# lavInspect(, "gamma")) ignores the clusters.

d <- HolzingerSwineford1939
d$id <- rep(1:43, each = 7)
d <- d[order(d$x1), ] # large effect of the clusters
d$id <- rep(1:43, each = 7)
test <- sapply(c("listwise", "ml"), function(missing) {
  fit1 <- cfa("f =~ x1 + x2 + x3 + x4", d, estimator = "MLR",
              cluster = "id", missing = missing, meanstructure = TRUE)
  fit0 <- cfa("f =~ a*x1 + a*x2 + a*x3 + x4", d, estimator = "MLR",
              cluster = "id", missing = missing, meanstructure = TRUE)
  lavTestLRT(fit1, fit0, method = "satorra.2000")[2, "Chisq diff"]
})
# there are no missing values
differs(test["ml"], test["listwise"], tol = 0.05 * test["listwise"])
