# N134: lavTestLRT(method = "satorra.2000"): the test is wrong, without a message,
# if the observed variables have another order in the two models.

cfa_mlm <- function(model) {
  quiet(cfa(model, HolzingerSwineford1939, estimator = "MLM"))
}
smaller <- cfa_mlm("f =~ NA*x1 + a*x1 + a*x2 + x3 + x4 + x5 \n f ~~ 1*f")
larger <- lapply(c("f =~ x1 + x2 + x3 + x4 + x5",
                   "f =~ x4 + x5 + x3 + x1 + x2"), cfa_mlm)
test <- sapply(larger, function(fit) {
  quiet(lavTestLRT(smaller, fit, method = "satorra.2000"))[2, "Chisq diff"]
})
cat("the same order, another order:", test, "\n")
differs(test[1], test[2], tol = 0.01)
