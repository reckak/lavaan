# N129: sampling.weights.type = "frequency" is ignored by MLR, without a message:
# the standard errors are not those of the replicated rows.

d <- HolzingerSwineford1939
d$k <- 1 + seq_len(nrow(d)) %% 3
model <- "f =~ x1 + x2 + x3"
fit <- quiet(cfa(model, d, estimator = "MLR", sampling.weights = "k",
                 sampling.weights.normalization = "none",
                 sampling.weights.type = "frequency"))
replicated <- cfa(model, d[rep(seq_len(nrow(d)), d$k), ], estimator = "MLR")
differs(sqrt(diag(vcov(fit))), sqrt(diag(vcov(replicated))), tol = 1e-3)
