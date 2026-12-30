# N156: lavScores() for ordered data and unweighted least squares stops with an
# internal message ("FIXME: this should not happen").

d <- HolzingerSwineford1939
items <- c("x1", "x2", "x3", "x4")
d[items] <- lapply(d[items], cut, 3, labels = FALSE)
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, ordered = items,
                 estimator = "ULSMV"))
fails(lavScores(fit), "should not happen")
