# N65: lavInspect(, "patterns") stops for two-level models with missing data
# if the groups have different covariates.

d <- Demo.twolevel
d$g <- ifelse(d$cluster %% 2 == 1, "a", "b")
d$y1[1:200] <- NA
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
    fw ~ x1 + x2
  level: 2
    fb =~ y1 + y2 + y3
"
fit <- quiet(sem(model, d, group = "g", group.label = c("a", "b"),
                 cluster = "cluster", missing = "ml"))
fails(lavInspect(fit, "patterns"))
