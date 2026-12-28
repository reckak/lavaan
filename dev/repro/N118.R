# N118: PML with missing = "available.cases" and sampling weights: the part of
# the single items ignores the weights.

set.seed(1)
n <- 300
f <- rnorm(n)
d <- as.data.frame(lapply(c(u1 = 1, u2 = 0.8, u3 = 0.9), function(l) {
  findInterval(l * f + rnorm(n), c(-0.5, 0.6))
}))
d$u1[1:80] <- NA
d$k <- 1 + seq_len(n) %% 3
fit <- function(data, ...) {
  coef(quiet(cfa("f =~ u1 + u2 + u3", data, ordered = c("u1", "u2", "u3"),
                 estimator = "PML", missing = "available.cases",
                 se = "none", test = "none", ...)))
}
differs(fit(d, sampling.weights = "k", sampling.weights.normalization = "none"),
        fit(d[rep(seq_len(n), d$k), ]), tol = 1e-3)
