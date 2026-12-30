# N133: lavTestLRT(method = "satorra.bentler.2010") depends on how the larger
# model is written: the estimates of the smaller model are copied by name.

cfa_mlm <- function(model) {
  quiet(cfa(model, HolzingerSwineford1939, estimator = "MLM"))
}
smaller <- cfa_mlm("f =~ NA*x1 + a*x1 + a*x2 + x3 + x4 + x5 \n f ~~ 1*f")
# the same model, with a fixed variance or a fixed loading
larger <- lapply(c("f =~ NA*x1 + x2 + x3 + x4 + x5 \n f ~~ 1*f",
                   "f =~ x1 + x2 + x3 + x4 + x5"), cfa_mlm)
test <- sapply(larger, function(fit) {
  quiet(lavTestLRT(smaller, fit, method = "satorra.bentler.2010"))[
    2, "Chisq diff"]
})
cat("the same larger model, written in two ways:", test, "\n")
differs(test[1], test[2], tol = 0.01)
