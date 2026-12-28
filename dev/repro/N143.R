# N143: lavScores() stops for ordered data (WLS) and several groups.

d <- HolzingerSwineford1939
d[paste0("x", 1:4)] <- lapply(d[paste0("x", 1:4)], cut, 3, labels = FALSE)
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, ordered = TRUE,
                 estimator = "WLS", group = "school"))
fails(lavScores(fit))
