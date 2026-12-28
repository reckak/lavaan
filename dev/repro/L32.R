# L32: estimator = "ULS" stops with an error if only the covariance matrix is
# given.

d <- HolzingerSwineford1939[paste0("x", 1:4)]
model <- "f =~ x1 + x2 + x3 + x4"
result <- tryCatch(
  coef(cfa(model, sample_cov = cov(d), sample_nobs = 301, estimator = "ULS")),
  error = conditionMessage
)
if (is.character(result)) {
  cat("error:", result, "\n")
  TRUE
} else {
  differs(result, coef(cfa(model, d, estimator = "ULS")), tol = 0.01)
}
