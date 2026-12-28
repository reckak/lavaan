# N117: PML with numeric variables and missing = "pairwise": one missing pair
# removes the casewise scores of the pairs that are observed.

d <- HolzingerSwineford1939
d$x1[1:60] <- NA
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, estimator = "PML",
                 missing = "pairwise", test = "none", se = "none"))
scores <- quiet(lavScores(fit))
# the pairs without x1 are observed: their scores are not zero
all(abs(scores[1:60, "f=~x2"]) < 1e-10) || anyNA(scores)
