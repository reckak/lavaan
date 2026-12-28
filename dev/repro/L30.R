# L30: fitMeasures() with another standard test: the scaled fit measures are
# missing (estimator = "MLM"), or there is an error (estimator = "MLR").

model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6"
measures <- c("chisq.scaled", "cfi.scaled", "rmsea.scaled")
available <- sapply(c("MLM", "MLR"), function(estimator) {
  fit <- cfa(model, HolzingerSwineford1939, estimator = estimator)
  value <- tryCatch(
    fitMeasures(fit, measures,
                fm_args = list(standard_test = "browne.residual.nt")),
    error = conditionMessage
  )
  print(value)
  is.numeric(value) && length(value) == 3 && !anyNA(value)
})
!all(available)
