# N157: missing = "ml" with clusters: the scaled test depends on whether standard
# errors are computed: with se = "none", the default is the expected information.

d <- HolzingerSwineford1939
d$x1[1:60] <- NA
d$id <- rep(1:43, 7)
test <- sapply(c("default", "none"), function(se) {
  fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4 + x5", d, missing = "ml",
                   cluster = "id", se = se, test = "yuan.bentler.mplus"))
  c(fitMeasures(fit, "chisq.scaled"))
})
print(test)
differs(test[1], test[2], tol = 0.01)
