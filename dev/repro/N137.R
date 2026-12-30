# N137: lavScores() for ordered data and estimator = "WLS": the scores of the
# thresholds have the wrong sign. The influence of a case on the estimates is
# proportional to vcov %*% score: compare it with leaving cases out.

d <- HolzingerSwineford1939
items <- paste0("x", 1:4)
d[items] <- lapply(d[items], cut, 3, labels = FALSE)
wls <- function(data, ...) {
  quiet(cfa("f =~ x1 + x2 + x3 + x4", data, ordered = items,
            estimator = "WLS", ...))
}
fit <- wls(d)
influence <- lavScores(fit) %*% vcov(fit)
cases <- seq(1, 301, by = 15)
change <- t(sapply(cases, function(i) coef(fit) - coef(wls(d[-i, ]))))
r <- diag(cor(influence[cases, ], change))
print(round(r, 2))
any(r[grep("|", names(coef(fit)), fixed = TRUE)] < 0)
