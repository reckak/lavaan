# N127: local sam() and "f ~ 0*1" in the model (the default of sem()): if the
# covariate does not have a mean of zero, its slope is estimated as about zero.

slopes <- sapply(c("", "\n f ~ 0*1"), function(x) {
  fit <- quiet(sam(paste("f =~ x1 + x2 + x3 \n f ~ x7", x),
                   HolzingerSwineford1939, meanstructure = TRUE, se = "none"))
  coef(fit)[["f~x7"]]
})
cat("slope without and with f ~ 0*1:", slopes, "\n")
differs(slopes[1], slopes[2], tol = 0.01)
