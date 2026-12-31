# N184: se = "none" is ignored with clusters (MLR), and with two-stage missing data:
# the standard errors are computed.

d <- transform(HolzingerSwineford1939, id = rep(1:43, 7))
d$x1[1:40] <- NA
model <- "f =~ x1 + x2 + x3 + x4"
fits <- list(cluster = quiet(cfa(model, d, estimator = "MLR", cluster = "id",
                                 se = "none")),
             two.stage = quiet(cfa(model, d, missing = "two.stage", se = "none")))
computed <- sapply(fits, function(fit) any(parTable(fit)$se > 0))
print(computed)
any(computed)
