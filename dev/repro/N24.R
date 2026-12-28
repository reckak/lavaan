# N24: the ML (Bartlett) scores are wrong if an observed dependent variable has
# an effect on the latent variable (m ~ x; f ~ m). They must be a weighted
# sum of the indicators only.

d <- HolzingerSwineford1939
fit <- sem("f =~ x1 + x2 + x3 \n x4 ~ ageyr \n f ~ x4", d,
           meanstructure = TRUE)
est <- lavInspect(fit, "est")
items <- c("x1", "x2", "x3")
loadings <- est$lambda[items, "f"]
weights <- loadings / diag(est$theta)[items]
dev <- t(d[items]) - est$nu[items, 1]
differs(lavPredict(fit, method = "ML"),
        colSums(weights * dev) / sum(weights * loadings))
