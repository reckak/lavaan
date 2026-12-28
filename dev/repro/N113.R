# N113: local sam() with a mean structure: the twostep standard errors depend on
# the origin of the covariates (they are too small if the mean is not zero).

model <- "
  f =~ x1 + x2 + x3
  f ~ ageyr
"
se <- sapply(c(0, 13), function(shift) {
  d <- HolzingerSwineford1939
  d$ageyr <- d$ageyr - shift
  fit <- quiet(sam(model, d, meanstructure = TRUE, se = "twostep.robust"))
  sqrt(diag(vcov(fit)))[["f~ageyr"]]
})
cat("standard error, original and centered covariate:", se, "\n")
abs(se[1] / se[2] - 1) > 0.01
