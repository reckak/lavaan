# L20: lavPredict() for a two-level model with ordered items stops with
# "subscript out of bounds", instead of a message that this is not available.

d <- Demo.twolevel[1:800, ]
items <- c("y1", "y2", "y3")
d[items] <- lapply(d[items], function(x) 1 + (x > 0))
model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    fb =~ y1 + y2 + y3
"
fit <- quiet(cfa(model, d, cluster = "cluster", ordered = items,
                 estimator = "WLSMV", do.fit = FALSE))
any(fails(lavPredict(fit, level = 1), "subscript out of bounds"),
    fails(lavPredict(fit, level = 2), "subscript out of bounds"))
