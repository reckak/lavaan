# N61: the labels of "group:" blocks are ignored if their order differs from
# the order of the groups in the data. The parameters go to the wrong group.

d <- HolzingerSwineford1939
d$g <- ifelse(d$school == "Pasteur", "P", "G")
d <- d[order(d$g), ] # G is the first group
model <- "
  group: P
    f =~ x1 + x2 + x3
    x1 ~~ 0.7*x1
  group: G
    f =~ x1 + x2 + x3
    x1 ~~ 0.3*x1
"
fit <- quiet(cfa(model, d, group = "g"))
theta <- sapply(lavInspect(fit, "est"), function(x) x$theta["x1", "x1"])
differs(theta[c("P", "G")], c(0.7, 0.3))
