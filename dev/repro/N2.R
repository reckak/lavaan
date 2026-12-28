# N2: type = "yhat" for a two-level model only uses the scores of level 1: the
# means of the items and the scores of level 2 are missing.

d <- Demo.twolevel[1:800, ]
d$y1 <- d$y1 + 5
model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    fb =~ y1 + y2 + y3
"
fit <- cfa(model, d, cluster = "cluster", se = "none", test = "none",
           baseline = FALSE)
fw <- lavPredict(fit, level = 1)[, "fw"]
fb <- lavPredict(fit, level = 2)[, "fb"]
nu <- lavInspect(fit, "est")$cluster$nu["y1", 1]
# the loadings of y1 are 1
expected <- nu + fw + fb[match(d$cluster, unique(d$cluster))]
differs(lavPredict(fit, type = "yhat")[, "y1"], expected)
