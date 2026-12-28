# N86: sample.cov as a named list: the names are ignored if group.label gives
# another order, and the groups are mixed up.

d <- HolzingerSwineford1939
parts <- split(d[c("x1", "x2", "x3")], d$school)
fit <- quiet(cfa("f =~ x1 + x2 + x3", sample.cov = lapply(parts, cov),
                 sample.mean = lapply(parts, colMeans),
                 sample.nobs = lapply(parts, nrow),
                 group.label = c("Pasteur", "Grant-White")))
got <- lavInspect(fit, "sampstat")[["Pasteur"]]$mean
differs(got, colMeans(parts[["Pasteur"]]))
