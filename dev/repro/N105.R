# N105: missing = "ml.x": the chi-square is wrong if two variables are never
# observed together (missing = "ml" is right).

d <- HolzingerSwineford1939
d$x1[1:150] <- NA
d$x2[151:301] <- NA
chisq <- sapply(c("ml.x", "ml"), function(missing) {
  fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4 + x5", d, missing = missing))
  fitMeasures(fit, "chisq")
})
# there are no covariates: the two options are the same
differs(chisq[1], chisq[2], tol = 0.01)
