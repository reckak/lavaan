# L34: a two-level model with estimator = "MLM" stops with an obscure error,
# instead of a message that this estimator is not available.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    fb =~ y1 + y2 + y3
"
fails(quiet(cfa(model, Demo.twolevel[1:800, ], cluster = "cluster",
                estimator = "MLM")), "matrix/vector")
