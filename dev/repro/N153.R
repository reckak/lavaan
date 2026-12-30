# N153: lavPredict(assemble = TRUE) stops if some of the groups are not selected.

d <- HolzingerSwineford1939
d$g <- rep(c("a", "b", "c"), length.out = 301)
fit <- quiet(cfa("f =~ x1 + x2 + x3", d, group = "g", group.label = c("a", "c")))
fails(lavPredict(fit, assemble = TRUE), "subscript")
