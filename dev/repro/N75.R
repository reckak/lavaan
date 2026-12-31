# N75: correlation = TRUE with WLS and conditional.x = FALSE does not use the
# sampling weights everywhere.

d <- HolzingerSwineford1939
d <- d[!is.na(d$grade), ]
set.seed(1)
d$k <- 1 + rbinom(nrow(d), 2, 0.4)
twice <- d[rep(seq_len(nrow(d)), d$k), ]
model <- "f =~ x1 + x2 + x3 + x4 \n f ~ ageyr"
weighted <- quiet(sem(model, d, estimator = "WLS", correlation = TRUE,
                      conditional.x = FALSE, sampling.weights = "k",
                      sampling.weights.normalization = "none",
                      sampling.weights.type = "frequency"))
replicated <- quiet(sem(model, twice, estimator = "WLS", correlation = TRUE,
                        conditional.x = FALSE))
# frequency weights are the same as replicated rows
# (with sampling weights, the model has a mean structure)
differs(coef(weighted)[names(coef(replicated))], coef(replicated), tol = 1e-3)
