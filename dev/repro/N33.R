# N33: residuals(type = "casewise") stops if conditional.x = TRUE.

fit <- sem("f =~ x1 + x2 + x3 \n f ~ ageyr", HolzingerSwineford1939,
           conditional.x = TRUE)
items <- c("x1", "x2", "x3")
fails(out <- residuals(fit, type = "casewise")) ||
  differs(out[, items], lavPredict(fit, type = "resid")[, items])
