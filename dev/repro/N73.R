# N73: lavInspect(, "h1.information") stops for categorical data (WLSMV).

d <- HolzingerSwineford1939
d[paste0("x", 1:4)] <- lapply(d[paste0("x", 1:4)], cut, 3, labels = FALSE)
fit <- cfa("f =~ x1 + x2 + x3 + x4", d, ordered = TRUE)
fails(lavInspect(fit, "h1.information"), "rownames")
