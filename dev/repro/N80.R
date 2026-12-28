# N80: PML with numeric and ordered variables: a part of the gradient ignores
# the sampling weights, and the estimates are wrong.

set.seed(1)
n <- 300
f <- rnorm(n)
cut3 <- function(x) findInterval(x, c(-0.7, 0.6)) + 1L
d <- data.frame(u1 = cut3(f + rnorm(n)), u2 = cut3(0.8 * f + rnorm(n)),
                y1 = f + rnorm(n), y2 = 0.8 * f + rnorm(n),
                k = 1 + rbinom(n, 2, 0.4))
fit <- function(data, ...) {
  quiet(cfa("f =~ u1 + u2 + y1 + y2", data, estimator = "PML", se = "none",
            test = "none", ordered = c("u1", "u2"), ...))
}
weighted <- fit(d, sampling.weights = "k",
                sampling.weights.normalization = "none")
replicated <- fit(d[rep(seq_len(n), d$k), ])
differs(coef(weighted), coef(replicated), tol = 2e-3)
