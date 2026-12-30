# N164: sam() with two levels stops for missing = "ml".

d <- Demo.twolevel[Demo.twolevel$cluster <= 100, ]
d$y1[seq(1, nrow(d), by = 25)] <- NA
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
"
stopifnot(lavInspect(quiet(sem(model, d, cluster = "cluster", missing = "ml")),
                     "converged"))
fails(quiet(sam(model, d, cluster = "cluster", missing = "ml")))
