# N13: mdist = TRUE with type = "resid": the distance of a person without any
# observed value is 0 instead of NA.

d <- HolzingerSwineford1939
d[1, paste0("x", 1:4)] <- NA
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, missing = "ml"))
r <- lavPredict(fit, type = "resid", mdist = TRUE)
differs(unlist(attr(r, "mdist"))[1], NA)
