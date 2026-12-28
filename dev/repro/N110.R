# N110: missing = "ml": a case with covariates but without items has scores with
# conditional.x = FALSE (the expected value given the covariates), and NA with
# conditional.x = TRUE
d <- HolzingerSwineford1939[c("x1", "x2", "x3", "ageyr")]
d[5, 1:3] <- NA
score <- function(condx) {
  fit <- quiet(sem("f =~ x1 + x2 + x3\n f ~ ageyr", d, missing = "ml",
                   conditional.x = condx))
  lavPredict(fit)[5, 1]
}
quiet(is.na(score(TRUE)) != is.na(score(FALSE)))
