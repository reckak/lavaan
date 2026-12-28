# L31: correlation = TRUE with conditional.x = TRUE and estimator = "GLS": the
# baseline model does not converge, and the CFI is NA.

model <- "
  f1 =~ x1 + x2 + x3
  f2 =~ x4 + x5 + x6
  f3 =~ x7 + x8 + x9
  f1 + f2 + f3 ~ ageyr
"
fit <- quiet(sem(model, HolzingerSwineford1939, estimator = "GLS",
                 correlation = TRUE, conditional.x = TRUE))
cfi <- fitMeasures(fit, "cfi")
print(cfi)
is.na(cfi[[1]])
