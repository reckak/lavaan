# N59: lavInspect(fit, "data") stops for a two-level model with
# conditional.x = TRUE.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
fit <- sem(model, Demo.twolevel, cluster = "cluster", conditional.x = TRUE,
           do.fit = FALSE)
vars <- c("y1", "y2", "y3", "x1", "w1")
fails(data <- lavInspect(fit, "data")) ||
  differs(data[, vars], Demo.twolevel[vars])
