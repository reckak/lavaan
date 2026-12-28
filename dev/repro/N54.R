# N54: estimator = "MML" ignores the sampling weights without a warning. The
# estimates must be the same as for replicated rows.

set.seed(1)
n <- 200
f <- rnorm(n)
items <- c("u1", "u2", "u3")
d <- as.data.frame(lapply(1:3, function(j) as.integer(f + rnorm(n) > 0)))
names(d) <- items
d$weight <- ifelse(d$u1 == 1 & d$u2 == 1, 3, 1)
fit <- function(data, ...) {
  cfa("f =~ u1 + u2 + u3", data, ordered = items, estimator = "MML",
      se = "none", ...)
}
weighted <- fit(d, sampling.weights = "weight")
replicated <- fit(d[rep(seq_len(n), d$weight), ])
differs(coef(weighted), coef(replicated), tol = 0.01)
