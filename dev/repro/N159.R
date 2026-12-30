# N159: local sam() with conditional.x = TRUE and a factor that does not depend on
# the covariate: the covariance of both is fixed to zero, and the test is wrong.

model <- "f =~ x1 + x2 + x3 \n x9 ~ 0*1 + f + ageyr"
test <- sapply(c(FALSE, TRUE), function(conditional_x) {
  fit <- quiet(sam(model, HolzingerSwineford1939, meanstructure = TRUE,
                   conditional.x = conditional_x))
  c(fitMeasures(fit, c("chisq", "df")))
})
colnames(test) <- c("conditional.x = FALSE", "conditional.x = TRUE")
print(test)
differs(test[, 1], test[, 2], tol = 0.01)
