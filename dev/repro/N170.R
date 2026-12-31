# N170: local sam(): a defined parameter within one measurement block. se = "local"
# stops, and the default silently uses other standard errors (twostep).

model <- "f =~ x1 + a*x2 + x3 \n g =~ x4 + x5 + x6 \n g ~ f \n ac := a^2"
fit <- quiet(sam(model, HolzingerSwineford1939))
cat("se:", lavInspect(fit, "options")$se, "\n")
fails(sam(model, HolzingerSwineford1939, se = "local"), "Gamma.eta")
