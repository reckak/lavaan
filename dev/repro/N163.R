# N163: sam() with two levels stops for several groups.

d <- Demo.twolevel
d$g <- ifelse(d$cluster %% 2 == 1, "a", "b")
model <- "
  group: a
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
  group: b
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
"
stopifnot(lavInspect(quiet(sem(model, d, cluster = "cluster", group = "g")),
                     "converged"))
fails(quiet(sam(model, d, cluster = "cluster", group = "g")))
