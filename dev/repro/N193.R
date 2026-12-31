# N193: missing = "two.stage" (or "pairwise"): the first-order information is too large.
# With missing values, there is less information than with missing = "ml" and
# complete cases, not more. The expected value is that of missing = "ml", with
# (almost) the same estimates.

set.seed(2)
n <- 400
f <- rnorm(n)
Data <- as.data.frame(replicate(4, f + rnorm(n)))
for (i in 1:4) Data[sample(n, 60), i] <- NA
info <- function(missing) {
  fit <- quiet(cfa("f =~ V1 + V2 + V3 + V4", Data, missing = missing))
  sum(diag(lavInspect(fit, "information.first.order")))
}
differs(info("two.stage") / info("ml"), 1, tol = 0.2)
