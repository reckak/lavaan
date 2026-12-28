# N74: sam() stops for two-level models with conditional.x = TRUE.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
fails(sam(model, Demo.twolevel, cluster = "cluster", conditional.x = TRUE),
      "number of items to replace|subscript|non-conformable")
