# N182: parser = "old": a quoted label of a group is not recognized.

model <- "
  group: \"Grant-White\"
    f =~ x1 + 0.7*x2 + x3
  group: Pasteur
    f =~ x1 + 0.3*x2 + x3
"
fails({
  fit <- cfa(model, HolzingerSwineford1939, group = "school", parser = "old")
  est <- lavInspect(fit, "est")
  stopifnot(est$Pasteur$lambda["x2", 1] == 0.3,
            est[["Grant-White"]]$lambda["x2", 1] == 0.7)
})
