# N20: lavPredict(mdist = TRUE) uses the covariance matrix of the scores for
# complete data, also for cases with missing values. For one factor, the
# squared distance is score^2 / var(score), with
# var(score) = var(f) - se^2 for this case.

d <- HolzingerSwineford1939
d$x1[1:100] <- NA
d$x2[51:150] <- NA
fit <- cfa("f =~ x1 + x2 + x3", d, missing = "ml")
scores <- lavPredict(fit, se = "standard", mdist = TRUE)
var_f <- lavInspect(fit, "cov.lv")[1, 1]
var_scores <- var_f - attr(scores, "se")[[1]][, 1]^2
differs(attr(scores, "mdist")[[1]], scores[, 1]^2 / var_scores)
