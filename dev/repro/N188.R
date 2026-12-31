# N188: lavTestLRT(method = "satorra.bentler.2010"): the test depends on the order
# of the factors in the larger model. A covariance that is written in the other
# order (t ~~ v instead of v ~~ t) does not get the estimate of the smaller model.

fit <- function(model) {
  cfa(model, HolzingerSwineford1939, estimator = "MLM", std.lv = TRUE)
}
v <- "v =~ x1 + x2 + x3"
t <- "t =~ x4 + x5 + x6"
s <- "s =~ x7 + x8 + x9"
smaller <- fit(paste(v, t, s, "v ~~ 0*s", "t ~~ 0*s", sep = "\n"))
larger <- lapply(list(c(v, t, s), c(s, t, v)), function(m) {
  fit(paste(m, collapse = "\n"))
})
test <- sapply(larger, function(fit) {
  quiet(lavTestLRT(smaller, fit, method = "satorra.bentler.2010"))[
    2, "Chisq diff"]
})
differs(test[2], test[1], tol = 0.01)
