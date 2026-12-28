# N48: a two-level model with conditional.x = TRUE and a covariate at level 2
# that is a dependent variable at level 1 (x1 ~ x2) stops with the obscure
# message "subscript out of bounds".

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
    x1 ~ x2
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ x1
"
fails(sem(model, Demo.twolevel, cluster = "cluster", conditional.x = TRUE),
      "subscript out of bounds")
