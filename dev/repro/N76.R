# N76: the tests "peba4" and "..._ug" with frequency weights are not the same
# as with replicated rows.

d <- HolzingerSwineford1939
d <- d[!is.na(d$grade), ]
set.seed(1)
d$k <- 1 + rbinom(nrow(d), 2, 0.4)
twice <- d[rep(seq_len(nrow(d)), d$k), ]
model <- "f =~ x4 + x5 + x6 + x1 + x2"
found <- sapply(c("peba4", "peba4_ug"), function(test) {
  weighted <- quiet(cfa(model, d, test = test, sampling.weights = "k",
                        sampling.weights.normalization = "none",
                        sampling.weights.type = "frequency"))
  replicated <- quiet(cfa(model, twice, test = test))
  p <- lapply(list(weighted, replicated), function(fit) {
    fit@test[[2]][c("stat", "pvalue")]
  })
  differs(p[[1]], p[[2]], tol = 0.1, label = test)
})
any(found)
