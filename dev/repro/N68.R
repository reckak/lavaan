# N68: estimator = "MML" ignores se = "first.order" without a warning: the
# standard errors are those of the observed information. In a finite sample,
# the two are never equal.

set.seed(1)
n <- 200
f <- rnorm(n)
items <- c("u1", "u2", "u3")
d <- as.data.frame(lapply(1:3, function(j) as.integer(f + rnorm(n) > 0)))
names(d) <- items
se <- lapply(c("standard", "first.order"), function(se) {
  fit <- cfa("f =~ u1 + u2 + u3", d, ordered = items, estimator = "MML",
             se = se)
  sqrt(diag(vcov(fit)))
})
cat("standard:", signif(se[[1]], 5), "\nfirst.order:", signif(se[[2]], 5), "\n")
max(abs(se[[2]] / se[[1]] - 1)) < 1e-6
