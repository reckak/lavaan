# N46: two-level models with several groups, conditional.x = TRUE, and a
# covariate at both levels: sem() stops with "number of items to replace is
# not a multiple of replacement length".

d <- Demo.twolevel
d$g <- d$cluster %% 2
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ x1 + w1
"
model <- paste("group: 1", model, "group: 2", model)
fails(sem(model, d, cluster = "cluster", group = "g", conditional.x = TRUE,
          se = "none", test = "none"), "number of items")
