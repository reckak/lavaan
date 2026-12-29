# N131: ordered data, covariates with conditional.x = FALSE: if the covariate of
# a single case is missing, lavPredict() stops with an error of optim(). The
# scores of the other cases do not depend on this value.

items <- paste0("x", 1:6)
d <- HolzingerSwineford1939
d[items] <- lapply(d[items], function(x) {
  as.integer(cut(x, quantile(x, c(0, 0.3, 0.6, 1)), include.lowest = TRUE))
})
model <- "visual =~ x1 + x2 + x3
          textual =~ x4 + x5 + x6
          visual + textual ~ ageyr"
fit <- quiet(sem(model, d, ordered = items, conditional.x = FALSE,
                 missing = "pairwise"))
new <- d[1:6, ]
expected <- quiet(lavPredict(fit, newdata = new))[-3, ]
new$ageyr[3] <- NA
got <- tryCatch(quiet(lavPredict(fit, newdata = new)),
                error = function(e) conditionMessage(e))
if (is.character(got)) {
  cat("error:", got, "\n")
  TRUE
} else {
  # (the score of the case with the missing value: a matter of definition)
  differs(got[-3, ], expected, tol = 1e-3)
}
