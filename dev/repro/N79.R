# N79: lavTestLRT(method = "satorra.bentler.2010") stops if
# conditional.x = TRUE.

d <- HolzingerSwineford1939
fits <- lapply(c("f =~ x1 + x2 + x3 + x4", "f =~ x1 + a*x2 + a*x3 + x4"),
               function(measurement) {
  sem(paste(measurement, "\n f ~ ageyr"), d, estimator = "MLR",
      conditional.x = TRUE, meanstructure = TRUE)
})
fails(lavTestLRT(fits[[1]], fits[[2]], method = "satorra.bentler.2010"))
