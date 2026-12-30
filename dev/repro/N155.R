# N155: lavResiduals() stops for ML with missing = "two.stage".

d <- HolzingerSwineford1939
d$x1[1:30] <- NA
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, missing = "two.stage"))
fails(quiet(lavResiduals(fit)))
