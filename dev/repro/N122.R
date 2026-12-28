# N122: two-level models: lavTestLRT(method = "satorra.2000",
# a_method = "exact") stops with an obscure error.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    fb =~ y1 + %sy2 + y3
"
fits <- lapply(c("", "1*"), function(x) {
  sem(sprintf(model, x), Demo.twolevel, cluster = "cluster", estimator = "MLR")
})
fails(lavTestLRT(fits[[1]], fits[[2]], method = "satorra.2000",
                 A.method = "exact"), "length")
