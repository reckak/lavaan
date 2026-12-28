# L13: lavPredict() stops with "subscript out of bounds" for a two-level model
# with several groups.

d <- Demo.twolevel[1:800, ]
d$g <- 1 + d$cluster %% 2
model <- "
  group: 1
    level: 1
      fw =~ y1 + y2 + y3
    level: 2
      fb =~ y1 + y2 + y3
  group: 2
    level: 1
      fw =~ y1 + y2 + y3
    level: 2
      fb =~ y1 + y2 + y3
"
fit <- cfa(model, d, cluster = "cluster", group = "g", do.fit = FALSE)
any(fails(lavPredict(fit, level = 1), "subscript out of bounds"),
    fails(lavPredict(fit, level = 2), "subscript out of bounds"))
