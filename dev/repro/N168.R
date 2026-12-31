# N168: random numbers in the arguments, for example cfa(model, d[sample(n), ]): the
# seed is restored to the state before the data are drawn, so every call in a loop
# (a bootstrap, a simulation) uses the same sample.

set.seed(1)
d <- HolzingerSwineford1939
est <- replicate(3, coef(quiet(cfa("f =~ x1 + x2 + x3 + x4",
                                   data = d[sample(301, replace = TRUE), ])))[[1]])
cat("three samples:", est, "\n")
length(unique(est)) == 1L
